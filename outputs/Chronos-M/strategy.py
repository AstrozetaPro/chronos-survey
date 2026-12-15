"""Weighted fair queue and persistent archive exploration cursor."""
from common import *
import collections,time
from statistics import median
import priority,preflight
import discovery
from transport import host,routes

def lane(k):
    return 'track' if priority.index()['groups'].get(k,{}).get('kind')=='recovery' else 'blind'
def endpoint(e):return host(routes(e)[0])
def merits(k,ids,meta,groups):
    g=groups.get(k,{})
    ts=[meta[e][0] for e in ids if e in meta]
    span=round((max(ts)-min(ts))*1440) if ts else 0
    length=median([meta[e][2] for e in ids if e in meta] or [0])
    limit=median([product(e)['limit'] for e in ids if external(e)] or [0])
    if g.get('kind')=='recovery':
        paired=sum(any(row.get('paired') or row.get('explicit') for row in exp.values()) for exp in g['exposures'].values())
        return 1000*(paired>0)+min(99,len(g['candidates']))+min(span,90)/5+min(len(ids),18)
    # Strict high-value status is separate from the relative score of ordinary batches.
    return round(1000*(g.get('kind')=='blind')+min(span,180)/6+min(18,len(ids))+min(length,600)/15+
                 min(20,max(0,limit-19)*5)+8*(source(k) in ('DECam','Pan-STARRS1')),2)
def value(k,scores,rates):
    # Modest speed bonus within a science tier. Keep high-value groups ahead.
    if not rates:return (False,scores.get(k,0))
    return (bool(priority.index()['groups'].get(k)),scores.get(k,0)+min(25,5*math.log2(1+rates.get(k,0)/1048576)))
def ordered(jobs):
    info=priority.index()
    scores=info.get('scores',{})
    lanes={'blind':[],'track':[]}
    for k in jobs:lanes[lane(k)].append(k)
    rates=preflight.rates()
    for keys in lanes.values():keys.sort(key=lambda k:value(k,scores,rates),reverse=True)
    turn=load(PLAN,{}).get('turn',0)
    out={}
    seq=['blind','track','blind']
    while any(lanes.values()):
        want=seq[turn%3]
        if not lanes[want]:want='track' if want=='blind' else 'blind'
        k=lanes[want].pop(0)
        out[k]=jobs[k]
        turn+=1
    return out
def pick(todo,blocked=None):
    tick=time.time()
    available=[i for i,t in enumerate(todo) if t[0]<=tick]
    if not available:return min(range(len(todo)),key=lambda i:todo[i][0])
    plan=load(PLAN,{})
    turn=plan.get('turn',0)
    want=['blind','track','blind'][turn%3]
    choices=[i for i in available if lane(todo[i][1])==want] or available
    scores=priority.index().get('scores',{})
    rates=preflight.rates()
    def rank(i):
        _,k,ids,_=todo[i]
        return (int((WORK/(k+'.pending.json')).exists() or all(path_for(e).exists() for e in ids)),value(k,scores,rates))
    chosen=max(choices,key=rank)
    plan['turn']=(turn+1)%3
    save(PLAN,plan)
    return chosen

def refresh(check,report,initial=False):
    if not ARCHIVE.exists():return
    state=load(PLAN,{})
    db=archive()
    # Keep independent fields in every discovery round, even with an active recovery arc.
    tasks=[('ps',*discovery.FIELDS[0]), ('no',*discovery.FIELDS[0]), ('cn',1,2)] + list(discovery.additional_fields())
    for t in discovery.FIELDS:
        tasks.extend((provider,*t) for provider in ('ps','no','ir','sm','ptf','wise','vista','vst','sdwide','wir','esox','tm','tm6'))
    import wide_archive as wide
    tasks.extend(('sdrun',run,cam) for run in wide.runs() for cam in range(1,7))
    for i in range(1,17):
        tasks.extend(('cn',i,j) for j in range(1,5) if (i,j)!=(1,1))
    tasks.extend(('ca',d,m) for m in (52700,53900,54500,55100) for d in (2,3,4))
    blind=[t for t in dict.fromkeys(tasks) if str(t) not in db['queries']]
    p=state.get('sky_cursor',0)
    # Rotate around independent low-latitude fields if the initial list is exhausted.
    if not blind:
        lon=(p*137.508)%360
        dec=round(23.4*math.sin(math.radians(lon))+((p%5)-2)*2.3,4)
        blind=[(s,round(lon,4),dec) for s in ('ps','no','ir','sm','ptf','wise','vista','vst','sdwide','wir','esox','tm','tm6')]
    paused=discovery.cooling()
    if paused:
        report('Catalog retry delay · '+', '.join(f'{h} remaining {delay} s' for h,delay in paused.items()))
        blind=[q for q in blind if discovery.catalog_host(q) not in paused]
    at=p%max(1,len(blind))
    blind=(blind[at:]+blind[:at])[:3 if initial else 2]
    state['sky_cursor']=p+len(blind)
    if initial and not (WORK/'sdss-runs.json').exists():blind.append(('sdruns',0,0))
    import coverage_plan
    coverage_plan.plan(check,report)
    targets=coverage_plan.tasks(8,paused)
    report(f'Independent fields {len(blind)} checks · Candidate coverage queries {len(targets)} checks')
    save(PLAN,state)
    settled=discovery.expand(blind+targets,check,report,budget=15 if initial else 30)
    coverage_plan.settle([q for q in targets if q in settled])
