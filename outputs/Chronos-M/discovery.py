"""Bounded public archive discovery, independent of science pixel downloads."""
from common import *
import wide_archive as wide
import sdss_wide,wircam,eso_extra,twomass
# The same adapters serve initial field exploration and candidate queries.
ADAPTERS={'wir':wircam,'sdwide':sdss_wide,'esox':eso_extra,**{f:twomass for f in twomass.SETS}}
def additional_fields():
    seeds=[]
    for f,mod in ADAPTERS.items():
        seeds.extend((f,*xy) for xy in getattr(mod,'FIELDS',()))
    return seeds+twomass.SEEDS
import io,hashlib,warnings,collections,threading,time
from queue import Queue,Empty
from urllib.error import HTTPError
import urllib.request as http
from urllib.parse import urlencode,urlparse,parse_qs
from statistics import median
from itertools import groupby

CADC='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca'
PS='https://ps1images.stsci.edu/cgi-bin/'
IR='https://irsa.ipac.caltech.edu/ibe/'
NO='https://datalab.noirlab.edu/'
CN='https://casdc.china-vo.org/mirror/ZTF-images-field-792/ZTF_data/'
NAMES={'DECam':('W84','DECam'),'mosaic_2':('807','Mosaic II'),'Mosaic3':('695','Mosaic3'),
       'newfirm':('695','NEWFIRM'),'90Prime':('V00','90Prime'),'MOSAIC':('695','Mosaic'),'mosaic_1':('695','Mosaic'),
       'mosaic_1_1':('695','Mosaic 1.1'),'90prime':('V00','90Prime')}
PROGRAMS={'2012B-0001':'DES','2014B-0404':'DECaLS','2015A-0801':'BASS','2016A-0453':'MzLS'}
FIELDS=[(36.49,-4.5),(150.1163,2.204),(52.95,-28.1),
        (34.475,-5.4),(53.125,-27.8),(9.5,-43.99),(41.1,-.99),(185.,0.),(213.41,54.95),
        (333.89,.88),(42.82,.02),(35.66,-6.4),(150.,1.7),(200.,-3.),(242.,-19.)]
def uid(s):return hashlib.sha256(s.encode()).hexdigest()[:14]
def iri(base,**args):return base+'?'+urlencode(args)
def ir_url(exp):
    t=exp.split('_')[1]
    return IR+f'data/ztf/products/sci/{t[:4]}/{t[4:8]}/{t[8:]}/{exp}.fits'
def endpoint(family,x,y,*dates):
    if family in ADAPTERS:return ADAPTERS[family].endpoint(family,x,y,*dates)
    if family in ('vista','vst','sdrun','sdsky'):return wide.endpoint(family,x,y,*dates)
    if family in ('sm','ptf','wise'):
        import providers
        return providers.endpoint(family,x,y)
    if family in ('cone','epoch'):
        a,b=dates
        q=f"SELECT TOP 2500 o.collection,p.productID,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,o.target_name,p.position_bounds FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID WHERE o.collection='CFHT' AND o.instrument_name='MegaPrime' AND p.productID LIKE '%p' AND p.time_bounds_lower BETWEEN {a} AND {b} AND INTERSECTS(p.position_bounds,CIRCLE('ICRS',{x},{y},0.07))=1"
        if family=='epoch':q=q.split(' AND INTERSECTS(')[0].replace('TOP 2500','TOP 9000')
        return iri(CADC+'/argus/sync',REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    if family=='ps':return iri(PS+'ps1filenames.py',ra=x,dec=y,type='warp',format='ascii')
    if family=='no':return iri(NO+'sia/calibrated_all',POS=f'{x},{y}',SIZE='0.09,0.09',FORMAT='image/fits',INTERSECT='OVERLAPS')
    if family=='ir':return iri(IR+'search/ztf/products/sci',POS=f'{x},{y}',SIZE=.11,ct='csv',COLUMNS='filefracday,field,filtercode,ccdid,qid,obsjd,exptime,ra,dec,infobits,seeing,maglimit')
    if family=='cn':return CN+f'field-000792_ccdid-{x:02}_qid-{y}/'
    if family=='ca':
        q=f"SELECT TOP 2500 o.collection,p.productID,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,o.target_name,p.position_bounds FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID WHERE o.collection='CFHT' AND o.target_name='D{x}' AND p.time_exposure>=90 AND p.productID LIKE '%p' AND p.time_bounds_lower BETWEEN {y} AND {y+600} ORDER BY p.time_bounds_lower"
        return iri(CADC+'/argus/sync',REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
_context=threading.local()
_slots=threading.BoundedSemaphore(4)
def _remaining(ceiling):
    if not hasattr(_context,'end'):return ceiling
    left=_context.end-time.monotonic()
    if left<=0 or _context.cancel.is_set():raise TimeoutError('Catalog search paused or timed out')
    return min(ceiling,left,_context.socket_timeout)

def get(url,cap=24000000,header=False):
    req=http.Request(url,headers={'Range':'bytes=0-40319'} if header else {})
    with http.urlopen(req,timeout=_remaining(38 if 'sdss.org/' in url else 24)) as f:
        limit=40320 if header else cap+1
        b=bytearray()
        while len(b)<limit:
            _remaining(1)
            part=getattr(f,'read1',f.read)(min(131072,limit-len(b)))
            if not part:break
            b.extend(part)
        if len(b)>cap:raise ValueError('Catalog size limit exceeded')
        if not header and getattr(f,'length',None):raise ConnectionError('Incomplete catalog response')
        return bytes(b)
def rect(c,width):
    x,y=c
    dx=width/max(.1,math.cos(math.radians(y)))
    return [[x-dx,y-width],[x+dx,y-width],[x+dx,y+width],[x-dx,y+width]]

def parse(task,b):
    family,x,y=task[:3]
    result={}
    def add(name,site,center,obs,mid,sec,band,url,width,mb,poly=None,chips=1,quality=0,lim=0,tile='',**extra):
        if not (45000<mid<70000 and 0<sec<=7200 and 0<=center[0]<360 and abs(center[1])<85):return
        field_id='f'+uid(name+str(tile or center))[:10]
        row=dict(**extra,name=name,site=site,field=field_id,center=center,obs=obs,t=round(mid,9),sec=sec,
                 band=re.sub('[^a-z0-9]','',str(band).lower())[:4] or 'x',url=url,
                 poly=poly or rect(center,width),bytes=int(mb*1000000),chips=chips,quality=quality,
                 limit=lim if math.isfinite(lim) else 0)
        if family=='ir':
            try:row['seeing']=float(r['seeing'])
            except (ValueError,TypeError):pass
            if not math.isfinite(row.get('seeing',0)):row.pop('seeing',None)
        k=(field_id,obs)
        if k not in result or quality>result[k]['quality']:result[k]=row
    if family in ADAPTERS:ADAPTERS[family].parse(family,x,y,b,add)
    elif family in ('vista','vst','sdrun'):wide.parse(family,x,y,b,add)
    elif family=='hsc':
        import hsc_access
        for args in b:hsc_access.add_frame(args,add)
    elif family in ('sm','ptf','wise'):
        import providers
        providers.parse(family,x,y,b,add)
    elif family in ('ca','cone','epoch'):
        entries=list(csv.DictReader(io.StringIO(b.decode())))
        if len(entries)>=(9000 if family=='epoch' else 2500):raise ValueError('Query limit reached. Narrow the time range')
        for r in entries:
            exp=r['productID']
            if not re.fullmatch(r'\d+p',exp) or not re.fullmatch(r'[ugriz]\.MP\d+',r['energy_bandpassName']):continue
            if not (r.get('position_bounds') or '').lower().startswith('polygon '):continue
            xy=list(map(float,r['position_bounds'].split()[1:]))
            poly=list(zip(xy[::2],xy[1::2]))
            if len(poly)<3:continue
            if family in ('cone','epoch'):
                center=[round(median(xy[::2])%360,2),round(median(xy[1::2]),2)]
                sec=float(r['time_exposure'])
                if sec>0:
                    add('CFHT MegaCam','T14',center,exp[:-1],float(r['time_bounds_lower'])+sec/172800,sec,
                        r['energy_bandpassName'][0],CADC+'/data/pub/CFHT/'+exp+'.fits.fz',.5,375,poly,36)
                continue
            center={2:[150.116,2.205],3:[214.86,52.68],4:[333.884,-17.734]}[x]
            if abs(median(xy[1::2])-center[1])>.15 or abs(median(xy[::2])-center[0])>.18:continue
            sec=float(r['time_exposure'])
            add('CFHT D'+str(x),'T14',center,exp[:-1],float(r['time_bounds_lower'])+sec/172800,sec,
                r['energy_bandpassName'][0],CADC+'/data/pub/CFHT/'+exp+'.fits.fz',.5,375,poly,36)
    elif family=='ps':
        for r in b.decode().splitlines()[1:]:
            a=r.split()
            if len(a)<10 or a[6]!='warp' or a[9]!='0' or not a[7].startswith('/rings.v3.skycell/'):continue
            url=iri(PS+'fitscut.cgi',ra=x,dec=y,size=1500,red=a[7],format='fits')
            add('Pan-STARRS1','F51',[x,y],'ps1:'+a[8].split('.wrp.')[-1],float(a[5]),43.,a[4],url,.0521,9.2)
    elif family=='no':
        from astropy.table import Table
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            tab=Table.read(io.BytesIO(b),format='votable')
        for r in tab:
            ins=str(r['instrument_name'])
            if ins not in NAMES or str(r['prodtype'])!='image' or str(r['proctype']).lower()!='instcal':continue
            url=str(r['access_url'])
            if not url.startswith(NO+'svc/cutout?'):continue
            args=parse_qs(urlparse(url).query)
            if 'siaRef' not in args or 'extn' not in args:continue
            site,name=NAMES[ins]
            if ins=='newfirm' and str(r['obs_id']).startswith('ct'):site='807'
            try:
                sec=float(r['exptime'])
                ts=datetime.strptime(str(r['date_obs']).rstrip('Z'),'%Y-%m-%dT%H:%M:%S.%f' if '.' in str(r['date_obs']) else '%Y-%m-%dT%H:%M:%S')
                mjd=(ts-datetime(1858,11,17)).total_seconds()/86400
                dist=math.hypot((float(r['s_ra'])-x)*math.cos(math.radians(y)),float(r['s_dec'])-y)
                if not math.isfinite(dist):continue
            except (TypeError,ValueError):continue
            project=str(r['project_code']) if 'project_code' in tab.colnames else ''
            add(name,site,[x,y],name+':'+str(r['obs_id']),mjd+sec/172800,sec,r['obs_bandpass'],url,.046,8,
                quality=-dist,project=project,survey=PROGRAMS.get(project,''))
    elif family=='ir':
        for r in csv.DictReader(io.StringIO(b.decode())):
            if int(r['infobits'])>=33554432:continue
            t=r['filefracday']
            if not re.fullmatch(r'\d{14}',t):continue
            fieldid=int(r['field']);cc=int(r['ccdid']);q=int(r['qid'])
            if fieldid==792 and cc==1 and q==1:continue
            tag=f"{fieldid:06}_{cc}_{q}"
            exp=f"ztf_{t}_{fieldid:06}_{r['filtercode']}_c{cc:02}_o_q{q}_sciimg"
            sec=float(r['exptime'])
            add('ZTF IRSA','I41',[float(r['ra']),float(r['dec'])],exp,float(r['obsjd'])-2400000.5+sec/172800,
                sec,r['filtercode'][-1],ir_url(exp),.49,38,lim=float(r['maglimit'] or 0),tile=tag)
    elif family=='cn':
        from astropy.io import fits
        ids=sorted(set(re.findall(rf'ztf_\d{{14}}_000792_z[gr]_c{x:02}_o_q{y}_sciimg(?=\.fits)',b.decode())))
        def path(e):return endpoint(*task)+e.split('_')[3][1]+'_band/'+e+'.fits'
        if ids:
            h=fits.Header.fromfile(io.BytesIO(get(path(ids[0]),header=True)))
            center=[h['CRVAL1'],h['CRVAL2']]
            for exp in ids:
                mjd=(datetime.strptime(exp[4:12],'%Y%m%d')-datetime(1858,11,17)).days+int(exp[12:18])/1e6
                add('ZTF 792 mirror','I41',center,exp,mjd+15/86400,30.,exp.split('_')[3][1],path(exp),.50,38,tile=f'{x}:{y}')
    return list(result.values())

def fetch(task):
    if task[0]=='sdruns':return wide.scan_runs(get)
    base=endpoint(*task)
    if task[0]=='sdsky':
        return wide.cone(task,get,parse)
    if task[0]=='epoch':
        b=get(base)
        if not b.startswith(b'collection,productID,'):raise ValueError('Invalid archive column definitions')
        return parse(task,b)
    if task[0]=='cn':b=b'\n'.join(get(base+c+'_band/') for c in 'gr')
    else:b=get(base)
    return parse(task,b)

def merge(db,task,records):
    # Full mosaics and ZTF quadrants have a single physical identity regardless of mirror.
    existing={r['obs']:r for r in db['rows'].values() if r['chips']>1 or r['name'].startswith('ZTF')}
    for r in records:
        if r['obs'] in existing:
            prev=existing[r['obs']]
            if r['url']!=prev['url'] and r['url'] not in prev.get('alternates',[]):
                prev.setdefault('alternates',[]).append(r['url'])
            continue
        f=r['field']
        db['fields'].setdefault(f,dict(name=r['name'],center=r['center'],site=r['site']))
        exp='a_'+uid(f+':'+r['obs'])
        saved=db['rows'].setdefault(exp,r)
        if r.get('project') and saved['url']==r['url']:saved.update(project=r['project'],survey=r.get('survey',''))
    db['queries'][str(task)]={'count':len(records),'time':now()}

def regroup(db):
    rows=db['rows']
    groups=collections.defaultdict(list)
    used={e for ids in db['jobs'].values() for e in ids}
    for e,r in rows.items():
        if e not in used:groups[int(r['t']),r['field']].append(e)
    for (day,fieldid),ids in sorted(groups.items()):
        # Deduplicate detector intersections, independent filters may form one short arc.
        ids=sorted(ids,key=lambda e:rows[e]['t'])
        unique=[]
        for e in ids:
            if not unique or (rows[e]['t']-rows[unique[-1]]['t'])*86400>3:unique.append(e)
        byband=collections.defaultdict(list)
        for e in unique:byband[rows[e]['band']].append(e)
        def good(part):
            if rows[part[0]].get('site')=='645' or rows[part[0]]['name']==wide.SD:
                return len(part)==5 and {rows[e]['band'] for e in part}==set('ugriz') and 270<(rows[part[-1]]['t']-rows[part[0]]['t'])*86400<310
            return len(part)>=6 and (rows[part[-1]]['t']-rows[part[0]]['t'])*1440>=27
        parts=[v for v in byband.values() if good(v)]
        if not parts and good(unique):parts=[unique]
        for v in parts:
            for j in range(0,len(v),100):
                part=v[j:j+100]
                if not good(part):continue
                band=rows[part[0]]['band'] if len({rows[e]['band'] for e in part})==1 else 'mix'
                key=f'{day}-{band}-{uid(str(part))[:6]}-{fieldid}'
                db['jobs'].setdefault(key,part)
    db['updated']=now()
    save(ARCHIVE,db)
    _clear()
def _clear():
    import common
    common._archive.cache_clear()
def catalog_host(q):
    return urlparse(wide.runs_url() if q[0]=='sdruns' else endpoint(*q)).hostname

def cooling():
    tick=time.time()
    return {h:math.ceil(v['until']-tick) for h,v in load(WORK/'catalog-health.json',{}).items() if v.get('until',0)>tick}

def _request(q,end,cancel,out):
    # Only the controller can commit a catalogue. A late DNS or TLS response
    # cannot change the cache, delay a user pause, or launch a follow-up URL.
    _context.socket_timeout=max(.05,(end-time.monotonic())*.80)
    _context.end=end
    _context.cancel=cancel
    try:
        try:result=fetch(q)
        except Exception as exc:out.put((q,None,exc))
        else:out.put((q,result,None))
    finally:_slots.release()

def expand(tasks,check=lambda:None,report=print,budget=30):
    db=archive()
    unique=list(dict.fromkeys(tasks))
    settled={q for q in unique if str(q) in db['queries']}
    health_file=WORK/'catalog-health.json'
    health=load(health_file,{})
    hosts={q:catalog_host(q) for q in unique if q not in settled}
    pending=list(hosts)
    if not pending:return settled
    end=time.monotonic()+budget
    cancel=threading.Event()
    out=Queue()
    active=collections.Counter()
    changed=False
    completed=0
    try:
        while pending or sum(active.values()):
            check()
            left=end-time.monotonic()
            if left<=0:break
            # Share the four slots between archives. Stop submitting to a
            # failing host while the second request verifies its availability.
            # Do not penalize a new host for just the last fraction of a second.
            while pending and sum(active.values())<4 and end-time.monotonic()>min(2,budget*.15):
                choices=[q for q in pending if health.get(hosts[q],{}).get('until',0)<=time.time()
                         and active[hosts[q]]<(1 if health.get(hosts[q],{}).get('fails') else 2)]
                if not choices or not _slots.acquire(blocking=False):break
                q=min(choices,key=lambda q:active[hosts[q]])
                pending.remove(q)
                active[hosts[q]]+=1
                threading.Thread(target=_request,args=(q,end,cancel,out),daemon=True).start()
            if not sum(active.values()):break
            try:q,records,error=out.get(timeout=min(left,.15))
            except Empty:continue
            check()
            host=hosts[q]
            active[host]-=1
            completed+=1
            settled.add(q)
            if error is not None:
                report(f'Catalog {q} temporarily unavailable · {str(error)[:85]}')
                # A bad row, a 404 or a query-size limit is local to this query.
                transient=isinstance(error,OSError) and (not isinstance(error,HTTPError)
                           or error.code in (408,429) or error.code>=500)
                if transient:
                    count=min(6,health.get(host,{}).get('fails',0)+1)
                    delay=min(1200,90*2**(count-2)) if count>=2 else 0
                    health[host]=dict(fails=count,until=time.time()+delay)
                    if delay:report(f'Catalog {host} Repeated connection failures. Retrying in {delay} s. Cached exposures remain available')
                continue
            health.pop(host,None)
            if q[0]=='sdruns':
                save(WORK/'sdss-runs.json',records)
                records=[]
            merge(db,q,records)
            changed=True
            report(f'Catalog {completed}/{len(hosts)} · {q} · {len(records)} images')
    finally:
        cancel.set()
        save(health_file,health)
        if changed:regroup(db)
    if completed<len(hosts):
        report(f'Catalog queries deferred {len(hosts)-completed} queries saved for later. Using the local index')
    return settled
