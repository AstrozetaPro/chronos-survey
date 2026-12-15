"""Offline, reversible quality flags and cross-night recovery for completed batches."""
from collections import Counter, defaultdict
import math
from statistics import median
from zipfile import BadZipFile
import numpy as np
from scipy.spatial import cKDTree
from common import (ROOT, RESULT, WORK, field, frame, chip_count, source_file, physical,
                    load, save, external, product, station, ztf)

FAST = 20.0  # arcsec/hour. Splits two independent checks, not a discovery limit.
VERSION = 1


def speed(t):
    return math.hypot(t['east'],t['north'])


def rescue_ids(record):
    """Zero-based tracks worth retaining for a second look. Always preserve original labels."""
    candidates=[]
    weak=set()
    for i,t in enumerate(record['tracks']):
        if t['status'] not in ('weak','background'):continue
        if t.get('hits',0)<6 or t.get('clean',0)<max(5,t['hits']-1):continue
        if t['rms_as']>.45 or speed(t)<FAST or t['response_ratio']>5:continue
        obs=t['observations']
        if len({physical(o['exposure']) for o in obs})<6:continue
        if (max(o['mjd'] for o in obs)-min(o['mjd'] for o in obs))*1440<8:continue
        if median(o['response'] for o in obs)<5:continue
        if t['status']=='weak':weak.add(i)
        else:candidates.append((t['rms_as'], -t['clean'], i))
    return weak | {i for _,_,i in sorted(candidates)[:24]}


def separation(a,b):
    """Offset from trapezoidal angular motion; not an orbit fit."""
    dt=24*(b['ref_mjd']-a['ref_mjd'])
    if not 12<abs(dt)<36:return
    dv=math.hypot(b['east']-a['east'],b['north']-a['north'])
    if dv>2.5:return
    scale=3600*math.cos(math.radians((a['dec']+b['dec'])/2))
    x=((b['ra']-a['ra']+180)%360-180)*scale-dt*(a['east']+b['east'])/2
    y=(b['dec']-a['dec'])*3600-dt*(a['north']+b['north'])/2
    sep=math.hypot(x,y)
    if sep<45:return sep,dv


def _pool(group):
    """Read only cached catalogue snapshots; a missing or ambiguous identity is not promoted."""
    from catalog import identify
    key=group['key']
    record=load(RESULT/(key+'.json'))
    ids=record['ids']
    if any(external(e) and (station(e)=='C51' or product(e).get('combined',1)>1 or
            not product(e).get('orbit_safe',True)) for e in ids):return []
    rows=[dict(record['tracks'][i],id=f'{key}-{i+1:04}',original_status=record['tracks'][i]['status'])
          for i in sorted(rescue_ids(record))]
    if not rows:return []
    e=ids[0]
    identify(rows,record['ref_mjd'],ztf(e),frame(e)[0] if external(e) else None,station(e),offline=True)
    return [t for t in rows if t['status']=='review']


def _controls(rows,group):
    """Count distinct off-night exposures near each position. No blank sky inferred across gaps."""
    obs=[o for t in rows for o in t['observations']]
    t=np.array([o['mjd'] for o in obs])
    sky=np.array([(o['ra'],o['dec']) for o in obs])
    repeats=np.zeros(len(t),int)
    coverage=np.zeros(len(t),int)
    used=set()
    for e in group['ids']:
        obsid=(station(e),physical(e))
        if obsid in used:continue
        used.add(obsid)
        center,scale=frame(e)
        xy=((sky-center+180)%360-180)*scale
        near=np.full(len(t),np.inf)
        for c in range(chip_count(e)):
            with np.load(source_file(e,c)) as src:
                tm=float(src['mjd'])
                pts=src['sources'][:,:2]
            if len(pts):
                dist=cKDTree(pts).query(xy,distance_upper_bound=50.)[0]
                near=np.minimum(near,np.where(np.abs(t-tm)>.5,dist,np.inf))
        repeats+=near<.8
        coverage+=np.isfinite(near)
    out={}
    start=0
    for row in rows:
        end=start+len(row['observations'])
        out[row['id']]=dict(matches=repeats[start:end].tolist(),coverage=coverage[start:end].tolist())
        start=end
    return out


def _stamp(p):
    try:s=p.stat()
    except FileNotFoundError:return None
    return [s.st_mtime_ns,s.st_size]


def _quality(groups,cache):
    """Compare the nearest independent nights on the same registered field, incrementally."""
    fields=defaultdict(list)
    for g in groups:
        if g['ids'] and g['key'].split('-')[0].isdigit():
            fields[field(g['ids'][0])].append((int(g['key'].split('-')[0]),g))
    res={}
    for items in fields.values():
        for day,g in items:
            rows=[t for t in g['targets'] if t['status'] in ('review','ambiguous') and speed(t)<FAST]
            if not rows:continue
            for t in rows:res[t['id']]=dict(matches=[0]*t['hits'],coverage=[0]*t['hits'],controls=[])
            # Limit reprocessing to two comparison groups. Never count the same exposure twice.
            others=sorted(((abs(day-d),-len(h['ids']),h['key'],h) for d,h in items if
                           1<=abs(d-day)<=14 and len(h['ids'])>=3))
            seen={(station(e),physical(e)) for e in g['ids']}
            for _,_,key,h in others:
                pids={(station(e),physical(e)) for e in h['ids']}
                if seen & pids:continue
                tag=g['key']+'|'+key
                stamp=[_stamp(RESULT/(v+'.summary.json')) for v in (g['key'],key)]
                old=cache.get(tag,{})
                if old.get('stamp')!=stamp:
                    try:old=dict(stamp=stamp,counts=_controls(rows,h))
                    except (OSError,ValueError,KeyError,EOFError,BadZipFile,IndexError):continue
                    cache[tag]=old
                seen.update(pids)
                for t in rows:
                    row=res[t['id']]
                    for name in ('matches','coverage'):
                        row[name]=[a+b for a,b in zip(row[name],old['counts'][t['id']][name])]
                    row['controls'].append(key)
                if len(res[rows[0]['id']]['controls'])>=2:break
            for t in rows:
                row=res[t['id']]
                n=sum(x>=3 for x in row['matches'])
                strong=sum(x>=5 for x in row['matches'])
                tested=sum(x>=3 for x in row['coverage'])
                t['repeat_positions']=n
                t['tested_positions']=tested
                if n>=max(3,math.ceil(t['hits']/2)) or strong>=2:
                    t['screening']='static'
                elif tested<3:t['screening']='untested'
                else:t['screening']='check' if n else 'clear'
                row['screening']=t['screening']
    return res


def _link(a,b,sep,dv,kind):
    if a['ref_mjd']>b['ref_mjd']:a,b=b,a
    a['partner']=b['id']
    b['partner']=a['id']
    return dict(first=a['id'],second=b['id'],offset_as=round(sep,2),delta_rate=round(dv,3),kind=kind)


def _edges(left,right=None):
    """Group by day then query in velocity space instead of comparing every historical pair."""
    by_day=defaultdict(list)
    for t in left if right is None else right:by_day[int(t['ref_mjd'])].append(t)
    trees={d:cKDTree([(t['east'],t['north']) for t in rows]) for d,rows in by_day.items()}
    for a in left:
        day=int(a['ref_mjd'])
        for d in range(day-2,day+3):
            if d not in trees:continue
            for i in trees[d].query_ball_point([a['east'],a['north']],2.5):
                b=by_day[d][i]
                if right is None and a['id']>=b['id']:continue
                delta=separation(a,b)
                if delta:yield (*delta,a,b)


def run(groups,tracks):
    """Annotate dashboard copies. Never rewrite the underlying single-night detections."""
    file=WORK/'screening-cache.json'
    try:cache=load(file,{})
    except (ValueError,EOFError):cache={}
    if cache.get('version')!=VERSION:cache=dict(version=VERSION,pool={},controls={})
    evidence=_quality(groups,cache['controls'])
    review=[t for t in tracks if t['status']=='review' and t.get('screening')!='static']
    pairs=[]
    for sep,dv,a,b in sorted(_edges(review),key=lambda t:t[:2]):
        if dv<=2 and 'partner' not in a and 'partner' not in b:
            pairs.append(_link(a,b,sep,dv,'primary'))
    anchors=[t for t in review if 'partner' not in t and speed(t)>=FAST]
    other=[]
    unchecked=[]
    for g in groups:
        if not any(g['counts'].get(s) for s in ('weak','background')):continue
        key=g['key']
        stamp=_stamp(RESULT/(key+'.json'))
        if not stamp:continue
        old=cache['pool'].get(key,{})
        if old.get('stamp')!=stamp:
            try:old=dict(stamp=stamp,rows=_pool(g))
            except (OSError,ValueError,KeyError,IndexError,EOFError):
                unchecked.append(key)
                continue
            cache['pool'][key]=old
        other.extend(dict(row) for row in old['rows'])
    # The same sky event can be present in overlapping detector products. Do not
    # promote a different reduction of an already identified set of detections.
    known=defaultdict(list)
    for t in tracks:
        if t['status']!='known':continue
        for o in t['observations']:known[station(o['exposure']),physical(o['exposure'])].append(o)
    def overlaps_known(t):
        count=0
        for o in t['observations']:
            observations=known.get((station(o['exposure']),physical(o['exposure'])),())
            factor=math.cos(math.radians(o['dec']))
            if any(3600*math.hypot(((o['ra']-q['ra']+180)%360-180)*factor,o['dec']-q['dec'])<1
                   for q in observations):count+=1
            if count>=2:return True
        return False
    edges=list(_edges([a for a in anchors if not overlaps_known(a)],
                      [b for b in other if not overlaps_known(b)]))
    degrees=Counter(t['id'] for _,_,a,b in edges for t in (a,b))
    for sep,dv,a,b in edges:
        if degrees[a['id']]!=1 or degrees[b['id']]!=1:continue
        if {physical(o['exposure']) for o in a['observations']} & {physical(o['exposure']) for o in b['observations']}:continue
        b['screening']='rescued'
        pairs.append(_link(a,b,sep,dv,'rescued'))
        tracks.append(b)
    save(file,cache)
    counts=dict(static=sum(t.get('screening')=='static' for t in tracks),
                rescued=sum(p['kind']=='rescued' for p in pairs),paired=len(pairs),
                untested=sum(t.get('screening')=='untested' for t in tracks))
    save(ROOT/'screening.json',dict(counts=counts,positions=evidence,pairs=pairs,unchecked=unchecked))
    return counts,pairs
