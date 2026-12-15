"""Persistent time/sky coverage for every surviving orbit sample, including the edges."""
from common import *
import priority,inventory,discovery
import numpy as np
import hashlib
from functools import lru_cache

STEP=.075
NEW_SITES={'sdwide':('645',),'wir':('T14',),'esox':('309','809'),
           'tm':('696','807'),'tmcal':('696','807'),'tm6':('696','807')}
SITES={**NEW_SITES,'vista':('W91',),'vst':('X11',),'sdsky':('645',),'ptf':('I41',),'sm':('Q55',),'wise':('C51',),'ps':('F51',),'no':('W84','807','695','V00'),'ir':('I41',),'cone':('T14',)}
@lru_cache(maxsize=48)
def observers(epochs,site):return priority.locations(epochs,site)

def tiles(a,b):
    # Rasterize every sampled direction, then bridge short neighboring steps.
    # Never fill the enormous empty box between disjoint near-Earth solutions.
    shifts=(b-a+180)%360-180
    d=np.max(np.abs(shifts),axis=1)
    sky=[a,b]
    for n in range(1,13):
        keep=(d>n*.038)&(d<=.5)
        if not keep.any():break
        sky.append(a[keep]+shifts[keep]*(n/(np.floor(d[keep]/.038)+1))[:,None])
    x,y=np.concatenate(sky).T
    good=np.isfinite(x)&np.isfinite(y)&(np.abs(y)<84.9)
    x=x[good]%360
    y=y[good]
    dec=(np.floor(y/STEP)+.5)*STEP
    dx=360/np.ceil(360*np.cos(np.radians(np.maximum(0,np.abs(dec)-STEP)))/STEP)
    ra=(np.floor(x/dx)+.5)*dx
    cells=set(zip(np.round(ra,6).tolist(),np.round(dec,6).tolist()))
    # Fill spaces inside the main cloud as well as covering each outlying trial.
    origin=x[0] if len(x) else 0
    dist=(x-origin+180)%360-180
    if len(x):
        mid=np.median(dist)
        my=np.median(y)
        core=(abs(dist-mid)<.24)&(abs(y-my)<.24)
        if core.any():
            for yy in np.arange(dec[core].min(),dec[core].max()+.001,STEP):
                dd=360/math.ceil(360*math.cos(math.radians(max(0,abs(yy)-STEP)))/STEP)
                for i in range(math.floor((dist[core].min()+origin)/dd),math.floor((dist[core].max()+origin)/dd)+1):
                    cells.add((round((i+.5)*dd%360,6),round(yy,6)))
    return cells

def generate(tr,providers=None):
    times=[o['mjd'] for o in tr['observations']]
    days=priority.HORIZON if 'state' not in tr else min(30,7+2*(max(times)-min(times)))
    lo,hi=math.floor(min(times)-days),math.ceil(max(times)+days)
    epochs=tuple(t/4 for t in range(lo*4,hi*4+1) if t/4!=tr['ref_mjd'])
    stations=priority.stations([tr])
    cells={}
    for provider,sites in (SITES if providers is None else providers).items():
        if provider=='sdwide' and (lo>55100 or hi<51000):continue
        if provider=='wir' and hi<53600:continue
        if provider=='esox':
            if hi<52730:continue
            if hi<56149:sites=('309',)
        if provider in ('tm','tm6','tmcal') and (hi<50500 or lo>52275):continue
        if provider=='vista' and (hi<55000 or lo>60100):continue
        if provider=='vst' and hi<55600:continue
        if provider=='sdsky' and (lo>54832 or hi<51000 or not any(abs(o['dec'])<4 for o in tr['observations'])):continue
        if provider=='ptf' and (hi<54832 or lo>57845):continue
        if provider=='sm' and hi<56658:continue
        if provider=='wise' and (hi<55175 or lo>60535 or (lo>55600 and hi<56639)):continue
        if provider=='ir' and hi<57754:continue
        if provider=='ps' and hi<54832:continue
        models=[]
        for site in sites:
            loc=priority.from_track(tr,stations,observers(epochs,site))
            models.append(dict(priority.predictions(tr,epochs,loc)))
        ordered=sorted(models[0])
        if len(ordered)<2:raise ValueError('No trial orbit fits this short arc')
        for a,b in zip(ordered,ordered[1:]):
            start=np.concatenate([m[a] for m in models])
            end=np.concatenate([m[b] for m in models])
            delta=min(abs((a+b)/2-t) for t in times)
            side=1 if b<min(times) else 0
            for x,y in tiles(start,end):
                if provider=='sdsky' and (abs(y)>1.4 or 62<x<298):continue
                dated=provider in NEW_SITES or provider in ('cone','vista','vst','sdsky')
                key=(provider,x,y,lo if dated else 0,hi if dated else 0)
                score=int(delta*4)*2+side+int(min(500,math.hypot((x-tr['observations'][0]['ra']+180)%360-180,y-tr['observations'][0]['dec'])*8))
                cells[key]=min(cells.get(key,100000),score)
    return cells

def plan(check=lambda:None,report=lambda x:None):
    tracks=priority.candidates()
    changes=0
    with inventory.db() as c:
        existing=dict(c.execute('select target,signature from plans'))
        extensions=dict(c.execute("select key,value from meta where key like 'sources_v1:%'"))
    names={tr['id'] for tr in tracks}
    for name in set(existing)-names:
        with inventory.db() as c:
            c.execute('delete from tiles where target=?',(name,))
            c.execute('delete from plans where target=?',(name,))
    for tr in tracks:
        check()
        name=tr['id']
        sig=hashlib.sha256(json.dumps([7 if max(o['mjd'] for o in tr['observations'])>=54800 or any(abs(o['dec'])<4 for o in tr['observations']) else 5,tr['observations'],tr.get('generation'),bool(tr.get('partner'))]+([tr.get('state')] if tr.get('focus') else []),sort_keys=True).encode()).hexdigest()
        marker='sources_v1:'+name
        incremental=existing.get(name)==sig
        if incremental and extensions.get(marker)==sig:continue
        if changes%10==0:report(f'Predicting coverage before and after the candidate observations · {name}')
        try:cells=generate(tr,NEW_SITES) if incremental else generate(tr)
        except ValueError as exc:
            report(f'{name} · {exc}')
            if incremental:continue
            with inventory.db() as c:
                c.execute("insert into events values(?,?,?,?,?)",(name,now(),'coverage_error',None,str(exc)))
                c.execute("delete from tiles where target=?",(name,))
                c.execute("insert or replace into plans values(?,?)",(name,sig))
            continue
        rev=tr.get('generation',0)
        weight=-4 if tr.get("focus") else 0 if rev else 1 if tr.get('partner') else 2
        with inventory.db() as c:
            if not incremental:c.execute('delete from tiles where target=?',(name,))
            c.execute("insert or replace into meta values(?,?)",(marker,sig))
            c.executemany('insert or ignore into tiles(provider,ra,dec,lo,hi,target,revision,rank) values(?,?,?,?,?,?,?,?)',
                ((*q,name,rev,weight*16+r) for q,r in cells.items()))
            c.execute("insert or replace into plans values(?,?)",(name,sig))
        changes+=1
    if changes:
        import survey_windows
        with inventory.db() as c:
            survey_windows.apply(c,check)
        # A revised track can reuse completed wide catalogue queries.
        for q in wide_queries():
            if str(q) in archive()['queries']:settle([q])
    return changes

def wide_queries():
    # One observation-table lookup can cover many thousands of window/sky intersections.
    with inventory.db() as c:
        periods=c.execute("select distinct lo,hi from tiles where provider='cone' and tries<2 and done=0 order by lo").fetchall()
    out=[]
    for lo,hi in periods:
        if out and lo<=out[-1][4]+1 and hi-out[-1][3]<=25:
            out[-1]=('epoch',0,0,out[-1][3],max(out[-1][4],hi))
        else:out.append(('epoch',0,0,lo,hi))
    return out

def tasks(limit=8,paused=()):
    if limit<=0:return []
    hosts={s:discovery.catalog_host((s,0,0,0,1) if s in ('cone','sdsky') else (s,0,0)) for s in SITES}
    chosen=[] if hosts['cone'] in paused else wide_queries()[:min(limit,2)]
    omit={s for s,h in hosts.items() if h in paused}
    # Keep the highest-ranked tiles first, but do not let a dense cloud
    # at a single archive use all eight slots while other sites are pending.
    reserve=[]
    with inventory.db() as c:
        while len(chosen)<limit:
            excluded=' and provider not in ('+','.join('?' for _ in omit)+')' if omit else ''
            rows=c.execute("""select provider,ra,dec,lo,hi from (select provider,ra,dec,lo,hi,tries,rank,rowid from tiles
                where done=0 and (provider!='cone' or tries>=2)"""+excluded+""" order by tries,rank,rowid limit 2000)
                group by provider,ra,dec,lo,hi order by min(tries),min(rank),min(rowid) limit ?""",(*omit,limit)).fetchall()
            if not rows:break
            host=hosts[rows[0][0]]
            same=[(s,x,y,a,b) if a or b else (s,x,y) for s,x,y,a,b in rows if hosts[s]==host]
            n=min(2,limit-len(chosen))
            chosen.extend(same[:n])
            reserve.extend(same[n:])
            omit.update(s for s,h in hosts.items() if h==host)
    return chosen+reserve[:limit-len(chosen)]

def settle(queries):
    cache=archive()['queries']
    with inventory.db() as c:
        for q in queries:
            ok=int(str(q) in cache)
            if q[0]=='epoch':
                c.execute("update tiles set tries=tries+1,done=? where provider='cone' and lo>=? and hi<=? and done=0",(ok,q[3],q[4]))
                continue
            coords=q if len(q)==5 else (*q,0,0)
            c.execute("""update tiles set tries=tries+1,done=? where provider=? and ra=? and dec=? and lo=? and hi=?""",(ok,*coords))

if __name__=='__main__':
    print(plan(report=lambda m:print(m,flush=True)))
    print(inventory.stats(),tasks())
