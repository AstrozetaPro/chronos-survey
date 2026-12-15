"""Short, calibrated ESO Phase 3 optical and NIR epochs via TAP and SODA.

Docs: https://archive.eso.org/cms/eso-data/programmatic-access.html
An NCOMBINE value counts input raw files, not necessarily independent times.
Keep the conservative upper bound for the orbit-quality gate.
"""
import csv,io,math,re
from urllib.parse import urlencode
from wide_archive import ESO,SODA

# instrument -> display name, MPC observatory, supported pixel scale and cutout
# half-width in degrees. Centres deliberately avoid the multi-chip focal-plane gaps.
CAMERAS={
    'VIMOS':('VIMOS','309',.19,.29,.034),
    'HAWKI':('HAWK-I','309',.1001,.115,.019),
    'SOFI':('SOFI','809',.28,.30,.032),
}
NAMES=tuple(v[0] for v in CAMERAS.values())
FIELDS=((283.81,-30.005),(240.0,-28.03),(330.69663,-32.77599),
        (137.96,-64.90),(353.54,-42.007),(146.99,7.75),
        (291.78,1.415),(167.065,-61.16),(163.35,-61.41))
COLUMNS='instrument_name,obs_collection,dataproduct_subtype,dp_id,s_ra,s_dec,t_min,t_max,t_exptime,t_resolution,n_obs,s_pixel_scale,filter,abmaglim'
MAXROWS=2000
def endpoint(f,x,y,*dates):
    x,y=float(x),float(y)
    if f!='esox' or not (0<=x<360 and abs(y)<85):raise ValueError('ESO Invalid field')
    # No mosaics from the same HAWK-I inputs, no deep multi-epoch coadds.
    q=(f"SELECT TOP {MAXROWS+1} {COLUMNS} FROM ivoa.ObsCore WHERE dataproduct_type='image' AND "
       "((instrument_name IN ('HAWKI','VIMOS') AND dataproduct_subtype='pawprint') "
       "OR (instrument_name='SOFI' AND obs_collection IN ('PESSTO','ePESSTOplus'))) "
       f"AND t_resolution<=1500 AND 1=CONTAINS(POINT('ICRS',{x},{y}),s_region)")
    if dates:
        start,end=map(float,dates)
        if not 40000<start<=end<90000:raise ValueError('ESO Invalid time range')
        q+=f' AND t_max>={start-1} AND t_min<={end+1}'
    return ESO+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q+' ORDER BY t_min'))
def parse(f,x,y,b,add):
    if f!='esox':raise ValueError('ESO Invalid archive source')
    data=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if set(COLUMNS.split(','))-set(data.fieldnames or ()):raise ValueError('ESO Invalid archive catalog response')
    rows=list(data)
    if len(rows)>MAXROWS:raise ValueError('ESO Catalog limit reached. Narrow the time range')
    seen=set()
    for r in rows:
        try:
            instr,project,sub=r['instrument_name'],r['obs_collection'],r['dataproduct_subtype']
            name,site,lo,hi,radius=CAMERAS[instr]
            if instr=='SOFI':
                if project not in ('PESSTO','ePESSTOplus') or sub:continue
            elif project!=instr or sub!='pawprint':continue
            uid=r['dp_id']
            if not re.fullmatch(r'ADP\.\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d+',uid):continue
            scale=float(r['s_pixel_scale'])
            start,end=float(r['t_min']),float(r['t_max'])
            exposure=float(r['t_exptime'])
            span=(end-start)*86400
            n=int(r['n_obs'])
            if not (lo<=scale<=hi and 45000<start<end<70000 and 0<exposure<=span+3
                    and span<=1500 and n>=1 and abs(span-float(r['t_resolution']))<=2):continue
            band=r['filter'].strip()
            if not band:continue
            lim=float(r['abmaglim']) if re.fullmatch(r'\d+(\.\d+)?',r['abmaglim'] or '') else 0
            obs=f'{instr}:{round(start*86400)}:{band}'
            if obs in seen:continue
            seen.add(obs)
            url=SODA+'?'+urlencode(dict(ID=uid,POS=f'CIRCLE {x} {y} {radius}'))
            mb=round(1.25*4*(7200*radius/scale)**2/1e6+.1,2)
            add(name,site,[x,y],obs,(start+end)/2,exposure,band,url,radius,mb,
                lim=lim,survey=project,archive_id=uid,combined=n,span=round(span,3),
                eso_instr=instr,pixel_scale=scale,tile=(x,y,project))
        except (ValueError,KeyError,TypeError,OverflowError):continue

def science_plane(a):
    if not a.is_image or not a.shape or len(a.shape)!=2 or min(a.shape)<48:return False
    h=a.header
    if 'CTYPE1' not in h or 'CTYPE2' not in h:return False
    tags=' '.join(str(h.get(k,'')) for k in ('EXTNAME','PRODCATG','BTYPE','HDUCLAS2')).upper()
    return not re.search(r'VARIANCE|WEIGHT|QUALITY|MASK|NOISE|ERROR|UNCERT|CONFIDENCE|BACKGROUND|BADPIX|(?:^|[^A-Z])(?:DQ|IVAR|VAR|RMS|ERR|WHT|BPM|SIGMA|FLAG)(?:[^A-Z]|$)',tags)

def epoch(h,r):
    instr=r['eso_instr']
    if instr not in CAMERAS or str(h.get('INSTRUME','')).strip()!=instr:raise ValueError('ESO Camera mismatch')
    if str(h.get('ARCFILE','')).split('.fits')[0]!=r['archive_id']:raise ValueError('ESO Product ID mismatch')
    if int(h['NCOMBINE'])!=r['combined']:raise ValueError('ESO Input exposure count mismatch')
    if 'PRODCATG' in h and h['PRODCATG'] not in ('SCIENCE.IMAGE','SCIENCE.MEFIMAGE'):raise ValueError('Unexpected ESO science image')
    start,end=float(h['MJD-OBS']),float(h['MJD-END'])
    t=(start+end)/2
    if not (math.isfinite(t) and end>start and abs(t-r['t'])*86400<=1 and abs((end-start)*86400-r['span'])<=1):
        raise ValueError('ESO Time window mismatch')
    return t
