"""One short-lived image-transfer profile per run, product and mirror."""
from common import *
import wide_archive,providers,discovery,transport as net
from concurrent.futures import ThreadPoolExecutor,as_completed
from http.client import HTTPException
from collections import defaultdict
import random
REPORT=WORK/'preflight.json'
def normalize(name):
    if name.startswith('CFHT'):return 'CFHT MegaCam'
    if name.startswith('ZTF'):return 'ZTF'
    return name
def product_name(e):
    return normalize(product(e)['name']) if external(e) else ('ZTF' if ztf(e) else 'CFHT MegaCam')
def key(e,domain):return product_name(e)+'@'+domain

def collect():
    import priority
    lines={}
    surveys=defaultdict(set)
    local=defaultdict(set)
    for e in priority.catalog_rows():
        name=product_name(e)
        if external(e) and product(e).get('survey'):surveys[name].add(product(e)['survey'])
        if external(e) and product(e).get('local_only') and path_for(e).is_file():local[name].add(physical(e))
        for url in net.routes(e):
            domain=net.host(url)
            row=lines.setdefault((name,domain),{})
            row.setdefault(physical(e),url)
    for name in (*(n for mod in set(discovery.ADAPTERS.values()) for n in mod.NAMES),*wide_archive.NAMES,*providers.NAMES,*(v[1] for v in discovery.NAMES.values()),'CFHT MegaCam','ZTF','Pan-STARRS1'):
        if not any(n==name for n,_ in lines):lines[name,'']={}
    return [dict(name=n,host=h,local=len(local[n]),surveys=sorted(surveys[n]),count=len(urls),samples=random.sample(list(urls.values()),min(2,len(urls))))
            for (n,h),urls in sorted(lines.items())]

def probe(row,normal,floor,check):
    scores=[]
    failures=[]
    invalid=0
    for url in row['samples']:
        check()
        try:
            ranged=row['host'] in ('casdc.china-vo.org','ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca')
            try:p=net.sample(url,2 if ranged else 1,check,unit=512*1024)
            except net.Invalid:
                if not ranged:raise
                p=net.sample(url,1,check,unit=512*1024)
            scores.append(int(p['speed']))
            if p['speed']>=normal*net.M:break
        except (net.Below,net.Invalid,HTTPException,OSError) as exc:
            if isinstance(exc,net.Invalid):invalid+=1
            failures.append(str(exc)[:72])
    best=max(scores,default=0)
    attempts=len(scores)+len(failures)
    if not attempts:level='empty'
    elif best>=normal*net.M:level='normal'
    elif attempts-invalid<2:level='retry'
    elif best>=floor*net.M:level='priority'
    elif scores:level='slow'
    else:level='offline'
    return dict(status=level,speed=best,attempts=attempts,errors=failures)

def measure(health,normal,floor,check,progress,previous=None):
    old={(r['name'],r['host']):r for r in (previous or {}).get('lines',[]) if r['count']}
    rows=collect()
    jobs=[]
    for row in rows:
        before=old.get((row['name'],row['host']))
        if before:
            for field in ('speed','attempts','status','errors'):row[field]=before[field]
        elif not row['count']:row.update(status='empty',speed=0,attempts=0,errors=[])
        else:jobs.append(row)
    profile=dict(time=(previous or {}).get('time',now()),normal=normal,floor=floor,lines=rows,complete=False)
    def publish():
        save(REPORT,{**profile,'lines':[{k:v for k,v in r.items() if k!='samples'} for r in rows]})
    if jobs:
        progress(0,len(jobs),'Sampling real archive images')
        publish()
        with ThreadPoolExecutor(3) as pool:
            work={pool.submit(probe,row,normal,floor,check):row for row in jobs}
            for i,f in enumerate(as_completed(work),1):
                check()
                r=work[f];r.update(f.result())
                progress(i,len(jobs),r['name']+' · '+(str(round(r['speed']/1024))+' KiB/s' if r['speed'] else 'No valid sample'))
                publish()
    profile['complete']=True
    health.bench={r['name']+'@'+r['host']:r for r in rows if r['count']}
    health.dirty=True
    publish()
    return profile

def plan(profile,health,items,threshold):
    # Each batch gets credit only for mirrors that can actually deliver its exposures.
    rates={};totals=defaultdict(int);available=defaultdict(int)
    for _,k,ids,_ in items:
        name=normalize(source(k))
        totals[name]+=1
        if health.blocked(k,ids,threshold(k)):continue
        available[name]+=1
        rates[k]=min((max((health.speed(e,net.host(u)) for u in net.routes(e)
                          if health.eligible(e,net.host(u),threshold(k))),default=0) for e in ids),default=0)
    profile.update(available=sum(available.values()),total=len(items),rates=rates)
    for r in profile['lines']:
        r.update(ready=available[r['name']],groups=totals[r['name']])
        r.pop('samples',None)
    save(REPORT,profile)
    return rates

@lru_cache(maxsize=2)
def _rates(token):
    return load(REPORT,{}).get('rates',{})
def rates():
    return _rates(REPORT.stat().st_mtime_ns) if REPORT.exists() else {}
