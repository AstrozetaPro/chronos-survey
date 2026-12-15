"""Exposure-level recovery opportunities and a separate, conservative blind-search rule."""
from common import *
from collections import defaultdict
from statistics import median
from functools import lru_cache

INDEX=ROOT/'priorities.json'
HINTS=ROOT/'followup-hints.json'
import focus
VERSION=9
HORIZON=7.0

def stamp():
    files=[focus.FILE,ROOT/"focus.py",ROOT/"strategy.py",ARCS,ARCHIVE,ROOT/'review.json',SEEDS,DATA/'ztf792-all.json',HINTS,ROOT/'common.py',ROOT/'inventory.py',ROOT/'priority.py']
    return [VERSION]+[f.stat().st_mtime_ns if f.exists() else 0 for f in files]

@lru_cache(maxsize=2)
def read_index(token):
    return load(INDEX,{'groups':{},'extra':{}})

def index():
    return read_index(INDEX.stat().st_mtime_ns if INDEX.exists() else 0)

def catalog_rows():
    rows={}
    zids=set(load(DATA/'ztf792-all.json',[]))
    for g in load(SEEDS,[]):zids.update(g['ids'])
    for exp in sorted(zids):
        if not re.fullmatch(r'ztf_\d{14}_000792_z[gr]_c01_o_q1_sciimg',exp):raise ValueError('Invalid ZTF ID')
        mjd=(datetime.strptime(exp[4:12],'%Y%m%d')-datetime(1858,11,17)).days+int(exp[12:18])/1e6
        rows[exp]=(mjd+15/86400,exp.split('_')[3][1],30,None)
    for e,r in archive()['rows'].items():
        rows[e]=(r['t'],r['band'],r['sec'],r['poly'])
    return rows

def candidates():
    reviewed=focus.targets()
    merged={name for tr in reviewed.values() for name in tr['parents']}
    tracks=[t for t in load(ROOT/'review.json',{}).get('tracks',[])
            if t['id'] not in merged and t.get('screening')!='static']
    tracks.extend(reviewed.values())
    branches=load(ARCS,{})
    for t in tracks:
        for o in t['observations']:
            o.setdefault('site',station(o.get('exposure',0)))
        if t['id'] in branches:
            extra=branches[t['id']]
            t['observations']+=extra['observations']
            t['state']=extra['state']
            t['generation']=extra['generation']
    return tracks

def ordinary(key,ids,jobs,meta):
    if len(ids)<12 or any(e not in meta for e in ids):return ''
    times=[meta[e][0] for e in ids]
    minutes=(max(times)-min(times))*1440
    exposure=median(meta[e][2] for e in ids)
    if external(ids[0]) and (len({product(e)['band'] for e in ids})!=1 or product(ids[0])['band'] not in ('u','g','r','i','z','y','vr')):return ''
    if minutes<90 or not (source(key).startswith('CFHT D') or source(key) in ('DECam','Mosaic II','Mosaic3')) or exposure<300:return ''
    day=int(key.split('-')[0])
    nearby=[k for k in set(jobs)|set(LOCAL) if (label(k)==label(key) if external(ids[0]) else source(k)==source(key)) and abs(int(k.split('-')[0])-day)==1]
    if not nearby:return ''
    return f'Deep-field search · {len(ids)} images · spanning {minutes:.0f} min · median exposure {exposure:.0f} s · adjacent night available'

def inside(sky,poly):
    import numpy as np
    if poly is None:
        # Nominal ZTF CCD01 Q1 envelope. Final footprint is checked with the actual WCS.
        return (abs(sky[:,0]-ZCENTER[0])<.86)&(abs(sky[:,1]-ZCENTER[1])<.54)
    origin=poly[0][0]
    poly=[(origin+(a-origin+180)%360-180,b) for a,b in poly]
    x,y=sky.T
    x=origin+(x-origin+180)%360-180
    ok=np.zeros(len(x),bool)
    a,b=poly[-1]
    for c,d in poly:
        if b!=d:ok^=((b>y)!=(d>y))&(x<(c-a)*(y-b)/(d-b)+a)
        a,b=c,d
    return ok

def locations(times,is_z):
    from astropy.coordinates import get_body_barycentric,EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download=False
    tt=Time(times,format='mjd')
    positions={'309':(-70.40417,-24.6272,2635.),'809':(-70.7347,-29.2584,2400.),'696':(-110.878139,31.680778,2306.),
               'W91':(-70.39743,-24.6157,2518.),'X11':(-70.40396,-24.627,2635.),
               '645':(-105.82058,32.78,2788.),'568':(-155.4761,19.8255,4139.),'Q55':(149.0699,-31.26997,1165.),'I41':(-116.8597,33.3483,1706.),'T14':(-155.4681,19.8253,4204.),'F51':(-156.257,20.707,3055.),
               'W84':(-70.8065,-30.169,2207.),'807':(-70.8065,-30.169,2207.),'695':(-111.600,31.958,2096.),'V00':(-111.600,31.958,2096.)}
    pos=(get_body_barycentric('earth',tt)-get_body_barycentric('sun',tt)).xyz.to_value('au').T
    # Geocentre only for finding potential spacecraft footprints before retrieval.
    if is_z=='C51':return dict(zip(times,pos))
    site=EarthLocation.from_geodetic(*positions[('I41' if is_z else 'T14') if isinstance(is_z,bool) else is_z])
    return dict(zip(times,pos+site.get_gcrs_posvel(tt)[0].xyz.to_value('au').T))

def predictions(t,epochs,site,seeds=None):
    """Coarse bound two-body trials fitted to the observed directions, not orbit solutions."""
    import numpy as np
    obs=sorted(t['observations'],key=lambda x:x['mjd'])
    ref=t['ref_mjd']
    h=np.array([o['mjd']-ref for o in obs])
    if len(h)<2 or np.ptp(h)<=0:return
    a,d=np.radians([[o['ra'],o['dec']] for o in obs]).T
    u=np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]
    p=np.array([site[o['mjd']] for o in obs])
    fit=np.linalg.pinv(np.c_[np.ones(len(h)),h])
    D,V=np.meshgrid(np.geomspace(.015,85,44),np.linspace(-.05,.05,31))
    D,V=D.ravel(),V.ravel()
    mu=.0002959122083
    norm=lambda x:np.linalg.norm(x,axis=-1)
    def acc(x):return -mu*x/norm(x)[:,None]**3
    x=site[ref]+D[:,None]*(fit@u)[0]
    v=(fit@p)[1]+np.outer(D,(fit@u)[1])+np.outer(V,(fit@u)[0])
    bound=norm(v)**2<2*mu/norm(x)
    D,x,v=D[bound],x[bound],v[bound]
    if not len(D) and not t.get('state'):return
    for i in range(3) if not t.get('state') else []:
        delta=[]
        for dt,observer,direction in zip(h,p,u):
            y=x+dt*v+.5*dt*dt*acc(x)-observer
            delta.append(y/norm(y)[:,None]-direction)
        delta=np.asarray(delta)
        if i<2:
            correction=(fit@delta.reshape(len(h),-1)).reshape(2,-1,3)
            x-=correction[0]*D[:,None]
            v-=correction[1]*D[:,None]
    if t.get('state'):
        states=np.array(t['state']).reshape(-1,7)
        x,v,D=states[:,:3],states[:,3:6],states[:,6]
    else:
        rms=np.sqrt(np.mean((delta**2).sum(2),axis=0))*206264.806
        ok=(rms<.85)&(norm(v)**2<2*mu/norm(x))
        if not ok.any():return
        x,v,D=x[ok],v[ok],D[ok]
    if seeds is not None:seeds.extend(np.c_[x,v,D].tolist())
    for sign in (1,-1):
        z,w=x.copy(),v.copy()
        last=ref
        for tm in sorted((e for e in epochs if (e-ref)*sign>0),reverse=sign<0):
            n=max(1,math.ceil(abs(tm-last)/.25))
            dt=(tm-last)/n
            for _ in range(n):
                w+=.5*dt*acc(z)
                z+=dt*w
                w+=.5*dt*acc(z)
            last=tm
            y=z-site[tm]
            y+=w*((D-norm(y))/173.1446327)[:,None]
            sky=np.degrees(np.c_[np.arctan2(y[:,1],y[:,0]),np.arcsin(y[:,2]/norm(y))])
            sky[:,0]%=360
            yield tm,sky

def spacecraft(e):
    import numpy as np
    with np.load(source_file(e,0)) as f:v=f['observer']
    if v.shape!=(3,) or not .96<np.linalg.norm(v)<1.04:raise ValueError('Invalid spacecraft position')
    return v

def stations(tracks):
    tracks=list(tracks)
    points=defaultdict(set)
    for t in tracks:
        for o in t['observations']:points[o.get('site','T14')].add(o['mjd'])
        points[t['observations'][0].get('site','T14')].add(t['ref_mjd'])
    sites={s:locations(sorted(times),s) for s,times in points.items()}
    if 'C51' in sites:
        for t in tracks:
            for o in t['observations']:
                if o.get('site')=='C51':sites['C51'][o['mjd']]=spacecraft(o['exposure'])
    return sites

def from_track(t,sites,targets):
    site=dict(targets)
    for o in t['observations']:site[o['mjd']]=sites[o.get('site','T14')][o['mjd']]
    site[t['ref_mjd']]=sites[t['observations'][0].get('site','T14')][t['ref_mjd']]
    return site

def match(meta,tracks):
    import numpy as np,bisect
    matches=defaultdict(dict)
    seq=sorted(meta,key=lambda e:meta[e][0])
    epochs=[meta[e][0] for e in seq]
    plans=[]
    points=defaultdict(set)
    for t in tracks:
        used={physical(o['exposure']) for o in t['observations'] if 'exposure' in o}
        times=[o['mjd'] for o in t['observations']]
        window=HORIZON if 'state' not in t else min(30,7+2*(max(times)-min(times)))
        possible=defaultdict(lambda:defaultdict(list))
        for exp in seq[bisect.bisect_left(epochs,min(times)-window):bisect.bisect_right(epochs,max(times)+window)]:
            tm,band,seconds,poly=meta[exp]
            if physical(exp) in used or tm==t['ref_mjd']:continue
            # Remote branches can be real for poorly constrained near-Earth arcs.
            # Test the actual site and exposure time instead of a distance cutoff.
            site=station(exp)
            possible[site][tm].append((exp,poly))
            points[site].add(tm)
        if possible:plans.append((t,possible))
    sites=stations([t for t,_ in plans])
    targets={s:locations(sorted(v),s) for s,v in points.items()}
    for t,possible in plans:
        for obs,times in possible.items():
            loc=from_track(t,sites,targets[obs])
            for tm,sky in predictions(t,times,loc):
                for exp,poly in times[tm]:
                    pts=sky[inside(sky,poly)]
                    if len(pts):
                        matches[exp][t['id']]=dict(samples=len(pts),total=len(sky),
                            bounds=np.round([pts.min(0),pts.max(0)],6).tolist(),paired=bool(t.get('partner') or t.get('state')))
    # Multiple cutouts of one exposure are not independent astrometry. If a single
    # cutout contains every trial, keep the most central one for this candidate.
    duplicates=defaultdict(list)
    for e,found in matches.items():
        if not external(e):continue
        for name,g in found.items():
            if g['samples']==g['total']:
                x,y=frame(e)[0]
                a,b=g['bounds']
                duplicates[(physical(e),name)].append((math.hypot(x-(a[0]+b[0])/2,y-(a[1]+b[1])/2),e))
    for (_,name),items in duplicates.items():
        for _,e in sorted(items)[1:]:
            matches[e].pop(name,None)
            if not matches[e]:del matches[e]
    # Independent, exposure-specific recovery predictions can extend the short-arc window.
    hints=load(HINTS,{})
    for e in meta:
        for label in hints.get(str(e),[]):
            if not isinstance(label,str) or not label.strip():raise ValueError('Invalid candidate ID')
            matches[e][label]=dict(explicit=True)
    return matches

def build(jobs,force=False):
    token=stamp()
    if not force and index().get('stamp')==token:return index()
    import inventory
    meta=catalog_rows()
    inventory.sync(meta)
    tracks=candidates()
    used={e for ids in LOCAL.values() for e in ids}
    for path in RESULT.glob('*-follow*.summary.json'):
        used.update(load(path)['ids'])
    for k,ids in jobs.items():
        if (RESULT/(k+'.summary.json')).exists():used.update(ids)
    with inventory.db() as c:
        eligible=set()
        for lo,hi in set((int(min(o['mjd'] for o in t['observations']))-31,int(max(o['mjd'] for o in t['observations']))+32) for t in tracks):
            eligible.update(r[0] for r in c.execute("select id from product where mjd between ? and ? and origin='catalog' and processed=0",(lo,hi)))
    eligible.update(load(HINTS,{}))
    matches=match({e:m for e,m in meta.items() if e not in used and str(e) in eligible},tracks)
    inventory.previous(matches,tracks)
    regular={e for ids in jobs.values() for e in ids}
    extra=defaultdict(list)
    # Freeze an incomplete follow-up group's identity across forecast revisions.
    # Already downloaded images must never lose their owning job.
    previous=index()
    import storage
    for key in storage.active():
        if key in previous.get('extra',{}) and not (RESULT/(key+'.summary.json')).exists():
            ids=previous['extra'][key]
            extra[key]=list(ids)
            regular.update(ids)
    frozen=set(extra)
    for exp in sorted(matches,key=lambda e:meta[e][0]):
        if exp in regular:continue
        tm,b,_,_=meta[exp]
        suffix=('-'+field(exp)) if external(exp) else ('-ztf' if ztf(exp) else '')
        # Separate a small mixed-priority set from large, previously held jobs.
        # Keep the original field suffix and never split an independent blind group.
        split='-focus' if any(n in focus.PAIRS for n in matches[exp]) else ''
        k=f'{int(tm)}-{b}-follow'+split+suffix
        n=1
        while (RESULT/(k+'.summary.json')).exists() or k in frozen:
            n+=1
            k=f'{int(tm)}-{b}-follow{n}'+split+suffix
        extra[k].append(exp)
    groups={}
    for key,ids in {**jobs,**extra}.items():
        links={str(e):matches[e] for e in ids if e in matches}
        if links:
            names=sorted({i for match in links.values() for i in match},key=lambda i:(
                i not in focus.PAIRS,not any(m.get(i,{}).get('paired') for m in links.values()),i))
            primary={n:[physical(e) for e in ids if n in links.get(str(e),{})] for n in names if n in focus.PAIRS}
            prefix=' · '.join(primary)+' · ' if primary else ''
            groups[key]=dict(kind='recovery',focus=primary,reason=prefix+f'Candidate follow-up · {len(links)} images may cover {len(names)} candidate tracks',
                             candidates=names,exposures=links)
        else:
            reason=ordinary(key,ids,jobs,meta)
            if reason:groups[key]=dict(kind='blind',reason=reason)
    # A changed arc must never silently discard a pending manual decision.
    assigned=regular.union(e for ids in extra.values() for e in ids)
    for key in set(load(HELD,{}))|frozen:
        if key not in jobs and key not in extra and key in previous['extra']:
            rest=[e for e in previous['extra'][key] if e not in assigned and e not in used]
            if rest:
                extra[key]=rest
                assigned.update(rest)
        if key not in groups and key in previous['groups'] and (key in jobs or key in extra):
            old=previous['groups'][key].copy()
            if key in extra and old.get('exposures'):
                old['exposures']={str(e):old['exposures'][str(e)] for e in extra[key] if str(e) in old['exposures']}
                old['candidates']=sorted({n for by_name in old['exposures'].values() for n in by_name})
                old['focus']={n:[physical(e) for e in extra[key] if n in old['exposures'].get(str(e),{})] for n in old['candidates'] if n in focus.PAIRS}
            groups[key]=old
    obj=dict(stamp=token,updated=now(),extra=dict(extra),groups=groups,tracks=len(tracks),records=len(meta))
    from strategy import merits
    # Independent-night coverage matters even if an ordinary group does not meet
    # the strict storage/download priority rules.
    nights=defaultdict(set)
    for j in jobs:nights[label(j) if external(jobs[j][0]) else source(j)].add(int(j.split('-')[0]))
    obj['scores']={k:merits(k,v,meta,groups) for k,v in {**jobs,**extra}.items()}
    for k,g in groups.items():
        if g.get('focus'):
            ids=jobs[k] if k in jobs else extra[k]
            obj['scores'][k]+=focus.priority_bonus(k,{e:g['exposures'].get(str(e),{}) for e in ids if e in meta},meta)
    for j,ids in jobs.items():
        if groups.get(j,{}).get('kind')=='recovery':continue
        day=int(j.split('-')[0])
        near=sum(0<abs(n-day)<=30 for n in nights[label(j) if external(ids[0]) else source(j)])
        obj['scores'][j]+=min(near,8)*3
    save(INDEX,obj)
    read_index.cache_clear()
    return obj

def assess(key,ids,check,override=None):
    """Look for measured peaks near individual model positions. Never promote a match to a track."""
    import numpy as np
    from scipy.spatial import cKDTree
    group=override or index()['groups'].get(key,{})
    if group.get('kind')!='recovery':return None
    is_z=ztf(ids[0])
    center,scale=frame(ids[0])
    tracks={t['id']:t for t in candidates() if t['id'] in group['candidates']}
    epochs={}
    images=[]
    for e in ids:
        check()
        for chip in range(chip_count(e)):
            with np.load(source_file(e,chip)) as f:
                epochs[e]=float(f['mjd'])
                images.append(dict(exp=e,ccd=chip,rms=float(f['rms']),peaks=len(f['sources'])))
    sites=stations(tracks.values())
    target_site=station(ids[0])
    targets=locations(sorted(set(epochs.values())),target_site)
    if target_site=='C51':targets={t:spacecraft(e) for e,t in epochs.items()}
    seeds=defaultdict(list)
    evidence=defaultdict(list)
    predicted=defaultdict(dict)
    for name,t in tracks.items():
        check()
        selected={epochs[e]:e for e in ids if name in group['exposures'].get(str(e),{})}
        for tm,sky in predictions(t,selected,from_track(t,sites,targets),seeds[name]):
            predicted[selected[tm]][name]=sky
    results=[]
    controls={}
    for e in ids:
        check()
        if str(e) not in group['exposures']:continue
        parts=[]
        for chip in range(chip_count(e)):
            with np.load(source_file(e,chip)) as f:parts.append(f['sources'])
        peaks=np.vstack(parts)
        tree=cKDTree(peaks[:,:2])
        controls[e]=tree
        for name in group['exposures'][str(e)]:
            line=dict(exposure=e,candidate=name,mjd=epochs[e])
            sky=predicted[e].get(name)
            if sky is None:
                line.update(status='needs_external_prediction')
            else:
                dist,idx=tree.query(((sky-center+180)%360-180)*scale,distance_upper_bound=2.)
                good=np.flatnonzero(np.isfinite(dist))
                line.update(status='positional_lead' if len(good) else 'no_nearby_peak',
                            trials=len(sky),matching_trials=len(good))
                if len(good):
                    for model in good:
                        pt=peaks[idx[model]]
                        if pt[2]>=5 and dist[model]<1.25 and not (external(e) and (product(e).get('combined',1)>1 or not product(e).get('orbit_safe',True))):
                            a,d=pt[:2]/scale+center
                            evidence[name].append((int(model),dict(exposure=e,mjd=epochs[e],ra=float(a),dec=float(d),site=target_site,response=float(pt[2]))))
                    boundaries=np.cumsum(list(map(len,parts)))
                    line['pixels']=[dict(ccd=int(np.searchsorted(boundaries,i,side='right')),x=float(peaks[i,3]),y=float(peaks[i,4])) for i in np.unique(idx[good])]
                    j=good[dist[good].argmin()]
                    pt=peaks[idx[j]]
                    line.update(nearest_as=round(float(dist[j]),3),ra_dec=(pt[:2]/scale+center).tolist(),
                                response=float(pt[2]),ccd=int(np.searchsorted(np.cumsum(list(map(len,parts))),idx[j],side='right')))
            results.append(line)
    # Remove repeated fixed sources before proposing new astrometry.
    for name,items in evidence.items():
        if not items:continue
        xy=(np.array([[o['ra'],o['dec']] for _,o in items])-center)*scale
        static=np.zeros(len(xy),int)
        for e,tree in controls.items():
            static+=tree.query(xy,distance_upper_bound=.75)[0]<.75
        evidence[name]=[item for count,item in zip(static,items) if count<max(3,len(controls)*.6)]
    # Accumulate mutually compatible short sets across filters, detectors and archives.
    # Seed indexes are valid only for exactly the same pre-fit orbit ensemble.
    import hashlib
    for name,items in list(evidence.items()):
        if not items:continue
        signature=hashlib.sha256(np.asarray(seeds[name],dtype='<f8').tobytes()).hexdigest()
        folder=ROOT/'followup'/'trials'
        folder.mkdir(parents=True,exist_ok=True)
        path=folder/(hashlib.sha256(name.encode()).hexdigest()+'.json')
        record=load(path,{})
        union=record.get('by_frame',{}) if record.get('signature')==signature else {}
        for e in ids:
            if name in group['exposures'].get(str(e),{}):
                points=[[i,o] for i,o in items if o['exposure']==e]
                if points:union[str(e)]=points
        save(path,dict(target=name,signature=signature,by_frame=union))
        evidence[name]=[pair for v in union.values() for pair in v]
    from refine import extend
    updates=extend(tracks,seeds,evidence,check)
    out=dict(batch=key,extensions=updates,measurements=results,finished=now(),note='Near prediction 2 arcsec from a source. Stationary sources and chance matches remain possible.')
    dest=ROOT/'followup'
    dest.mkdir(exist_ok=True)
    save(dest/(key+'.json'),out)
    if (ROOT/'data/exposures.sqlite3').exists():
        import inventory
        with inventory.db() as c:
            for r in results:
                name=r['candidate']
                inventory.audit(c,r['exposure'],name,tracks.get(name,{}).get('generation',0),r['status'],key)
    return dict(images=images,ref_mjd=median(epochs.values()),checks=len(results),
                leads=sum(r['status']=='positional_lead' for r in results))

def revisit(check,report):
    """Recover on already-cached nights as well. Index each arc revision exactly once."""
    memo=WORK/'reviewed-generations.json'
    done=load(memo,{})
    current=candidates()
    todo=[t for t in current if done.get(t['id'],-1)<t.get('generation',0)]
    if not todo:return
    batches=load(ROOT/'dashboard.json',{}).get('batches',[])
    rows=catalog_rows()
    cached={e:rows[e] for b in batches for e in b['ids'] if e in rows}
    if not cached:return
    check()
    matches=match(cached,todo)
    for b in batches:
        check()
        ids=[e for e in b['ids'] if e in matches]
        if not ids:continue
        if not all(source_file(e,c).exists() for e in ids for c in range(chip_count(e))):continue
        names=sorted({name for e in ids for name in matches[e]})
        info=dict(kind='recovery',candidates=names,exposures={str(e):matches[e] for e in ids})
        report(b['key'],len(names))
        tag=now().replace(':','').replace('+','_')
        assess(b['key']+'-cache-'+tag,ids,check,info)
    done.update({t['id']:t.get('generation',0) for t in todo})
    save(memo,done)
