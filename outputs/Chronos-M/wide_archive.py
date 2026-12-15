"""ESO epoch cutouts and SDSS Stripe 82 drift scans. No survey coadds as independent visits."""
import io,math,csv,re
from urllib.parse import urlencode
ESO='https://archive.eso.org/tap_obs/sync'
SODA='https://dataportal.eso.org/dataPortal/soda/sync'
SAS='https://data.sdss.org/sas/dr17/eboss/photoObj/'
SD='SDSS Stripe 82'
HSC='Subaru HSC'
INSTR={'vista':('VIRCAM','VISTA','W91'),'vst':('OMEGACAM','VST','X11')}
NAMES=('VISTA','VST',SD,HSC)
COLS='abmaglim,access_estsize,dataproduct_subtype,dp_id,filter,instrument_name,n_obs,obs_collection,obs_creator_did,s_dec,s_ra,s_pixel_scale,t_exptime,t_min,t_max,t_resolution'
RUNS=(4797,2700,2703,2708)
def endpoint(f,x,y,*dates):
    if f=='sdrun':return SAS+f'301/{int(x)}/photoField-{int(x):06}-{int(y)}.fits'
    if f=='sdsky':
        # Only request individual runs in the Stripe 82 interval, not the deep coadds.
        q=f"SELECT TOP 2000 f.run,f.camcol,f.field,f.ra,f.dec,f.mjd_r FROM Field f JOIN Run r ON r.run=f.run AND r.rerun=f.rerun WHERE r.stripe=82 AND f.rerun=301 AND f.run<100000 AND abs(f.dec-({y}))<0.13 AND (abs(f.ra-{x})<0.10 OR abs(f.ra-{x})>359.90)"
        return 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?'+urlencode(dict(cmd=q,format='csv'))
    ins=INSTR[f][0]
    q=f"SELECT TOP 2000 {COLS} FROM ivoa.ObsCore WHERE instrument_name='{ins}' AND dataproduct_type='image' AND 1=CONTAINS(POINT('ICRS',{x},{y}),s_region)"
    if dates:q+=f" AND t_min BETWEEN {float(dates[0])-1} AND {float(dates[1])+1}"
    else:q+=" AND (dataproduct_subtype='pawprint' OR obs_collection='KIDS') AND t_resolution<=1500 ORDER BY t_min"
    return ESO+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
def parse_eso(f,x,y,b,add):
    rows=csv.DictReader(io.StringIO(b.decode()))
    if 'dp_id' not in (rows.fieldnames or []):raise ValueError('ESO Invalid exposure table format')
    ins,name,site=INSTR[f]
    seen=set()
    for r in rows:
        try:
            survey=r['obs_collection']
            if r['instrument_name']!=ins or (r['dataproduct_subtype']!='pawprint' and not (f=='vst' and survey=='KIDS')):continue
            uid=r['dp_id']
            if not re.fullmatch(r'ADP\.\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d+',uid):continue
            start,end=float(r['t_min']),float(r['t_max'])
            span=86400*(end-start);sec=float(r['t_exptime'])
            if not (0<sec<=span+3 and span<=1500):continue
            count=int(r['n_obs'] or 0)
            if count<1 or not 0<float(r['s_pixel_scale'])<1:continue
            # Several public processing releases of one observation may overlap.
            band=r['filter']
            obs=f'{ins}:{round(start*86400)}:{band}'
            if obs in seen:continue
            seen.add(obs)
            url=SODA+'?'+urlencode(dict(ID=uid,POS=f'CIRCLE {x} {y} 0.042'))
            lim=float(r['abmaglim']) if re.fullmatch(r'\d+(\.\d+)?',r['abmaglim']) else 0
            add(name,site,[x,y],obs,(start+end)/2,sec,band,url,.042,2.8,lim=lim,survey=survey,
                archive_id=uid,combined=count,span=round(span,3),tile=(x,y,survey))
        except (ValueError,TypeError,OverflowError):continue

def sd_fields(b,run,cam):
    from astropy.io import fits
    with fits.open(io.BytesIO(b)) as hd:
        a=hd[1].data
        if len(a)>5000 or not ((a['RUN']==run)&(a['CAMCOL']==cam)).all():raise ValueError('SDSS Scan number mismatch')
        for r in a:
            if int(r['QUALITY']) not in (2,3) or int(r['RERUN'])!=301:continue
            yield int(run),int(cam),int(r['FIELD']),float(r['RA']),float(r['DEC']),list(map(float,r['MJD']))
def parse(f,x,y,b,add):
    if f in INSTR:return parse_eso(f,x,y,b,add)
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download=False
    if f=='sdrun':fields=list(sd_fields(b,x,y))
    else:
        # Metadata-only discovery returns whole run/camera keys, then fetches photoField.
        raise ValueError('SDSS Read the scan catalog first')
    if not fields:return
    times=Time([z[5] for z in fields],format='mjd',scale='tai').utc.mjd
    for (run,cam,num,ra,dec,_),ts in zip(fields,times):
        if not (0<run<100000 and 1<=cam<=6 and abs(dec)<1.4 and (ra<62 or ra>298)):continue
        for band,t in zip('ugriz',ts):
            ident=f'frame-{band}-{run:06}-{cam}-{num:04}'
            url=SAS+f'frames/301/{run}/{cam}/{ident}.fits.bz2'
            poly=[[ra+a,dec+b] for a,b in [(-.082,-.112),(.082,-.112),(.082,.112),(-.082,.112)]]
            if math.isfinite(t):
                add(SD,'645',[round(ra,6),round(dec,6)],ident,float(t)+744*.0263/86400,53.907456,band,url,.08,13.,poly,
                    tile=f'{run}:{cam}:{num}',scan=run,camcol=cam,number=num)

def runs():
    from common import WORK,load
    return list(dict.fromkeys([*RUNS,*load(WORK/'sdss-runs.json',[])]))
def runs_url():
    q='SELECT rerun,run FROM Run WHERE stripe=82'
    return 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?'+urlencode(dict(cmd=q,format='csv'))
def scan_runs(get):
    rows=get(runs_url()).decode().splitlines()
    result={int(a[1]) for a in csv.reader(rows) if len(a)==2 and a[0].strip()=='301' and a[1].isdigit() and 0<int(a[1])<100000}
    if not result:raise ValueError('SDSS Scan table unavailable')
    return sorted(result)
def refresh_runs(get):
    from common import WORK,save
    save(WORK/'sdss-runs.json',scan_runs(get))
    return []
def cone(task,get,parse):
    _,x,y,a,b=task
    text=get(endpoint(*task)).decode().splitlines()
    rows=[s for s in text if s and not s.startswith('#')]
    if not rows or not rows[0].lower().startswith('run,camcol'):raise ValueError('SDSS Invalid field catalog response')
    out=[]
    todo=set()
    for line in csv.DictReader(rows):
        r={k.lower():v for k,v in line.items()}
        if a-1<float(r['mjd_r'])<b+1:todo.add((int(r['run']),int(r['camcol'])))
    if len(rows)>2000 or len(todo)>12:raise ValueError('SDSS Narrow the search window')
    for run,cam in sorted(todo):
        q=('sdrun',run,cam)
        for row in parse(q,get(endpoint(*q))):
            ra,dec=row['center']
            if abs((ra-x+180)%360-180)<.12 and abs(dec-y)<.16 and a-1<row['t']<b+1:out.append(row)
    return out
