"""IRSA 2MASS Atlas scans. A scan is one lead, never six orbital measurements.

URLs and header definitions:
https://irsa.ipac.caltech.edu/ibe/docs/twomass/calibration/calibration/
https://irsa.ipac.caltech.edu/data/2MASS/docs/releases/allsky/doc/sec2_4a.html
For the calibration fields use individual scan images, never the deeper
multi-night calibration mosaics. The full releases already include the subsets.
"""
import csv,io,math,re
from datetime import date,datetime,timedelta
from urllib.parse import urlencode

ROOT='https://irsa.ipac.caltech.edu/ibe/'
SETS={'tm':('full','2MASS','sci'),'tm6':('sixxfull','2MASS 6X','lsc'),
      'tmcal':('calibration','2MASS Calibration','cal')}
NAMES=tuple(v[1] for v in SETS.values())
SAMPLES={('tmcal',132.81203,11.84773,51179,51209):'tm_calib1.csv',
         ('tmcal',89.28447,0.0189,51179,51209):'tm_calib2.csv',
         ('tm',52,-28):'tm_full.csv',('tm6',160,54):'tm_sixxfull.csv'}
SEEDS=list(SAMPLES)+[('tmcal',105.22232,48.48935),('tm6',80.,-69.),('tm6',10.68,41.27)]
COLUMNS='fname,scanno,ordate,hemisphere,coaddno,type,telname,filter,ut_date,ut,ns,nl,cdelt1,cdelt2,ra,dec,ra1,dec1,ra2,dec2,ra3,dec3,ra4,dec4'
MJD0=date(1858,11,17)
SITES={'n':('Hopkins','696'),'s':('CTIO','807')}

def endpoint(f,x,y,*dates):
    table=SETS[f][0]
    query=dict(POS=f'{x},{y}',ct='csv')
    if f=='tmcal' or dates:query['COLUMNS']=COLUMNS
    # J/H/Ks are acquired simultaneously; for the very dense calibration
    # fields ask only for J rather than counting three copies of the same scan.
    where=["filter='j'"] if f=='tmcal' else []
    if dates:
        lo,hi=(MJD0+timedelta(days=int(d)) for d in dates)
        if hi<lo or (hi-lo).days>366:raise ValueError('2MASS Invalid date range')
        if lo.day==1 and (hi+timedelta(days=1)).day==1 and lo.month==hi.month and lo.year==hi.year:
            where.append(f"ut_date LIKE '{lo:%y%m}%'")
        else:
            # UT_DATE is YYMMDD, hence BETWEEN is unsafe at the millennium.
            days=','.join("'"+(lo+timedelta(days=i)).strftime('%y%m%d')+"'" for i in range((hi-lo).days+1))
            where.append('ut_date IN ('+days+')')
    if where:query['WHERE']=' AND '.join(where)
    return ROOT+f'search/twomass/{table}/{table}?'+urlencode(query)

def _mjd(day,clock):
    if not re.fullmatch(r'\d{6}',day) or not re.fullmatch(r'\d\d:\d\d:\d\d(?:\.\d+)?',clock):
        raise ValueError('2MASS Missing scan time')
    d=datetime.strptime(day,'%y%m%d').date()
    if not 1997<=d.year<=2001:raise ValueError('2MASS Scan date out of range')
    t=datetime.strptime(clock,'%H:%M:%S.%f' if '.' in clock else '%H:%M:%S')
    return (d-MJD0).days+(t.hour*3600+t.minute*60+t.second+t.microsecond/1e6)/86400

def parse(f,x,y,b,add):
    table,name,kind=SETS[f]
    rows=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if not set(COLUMNS.split(','))<=set(rows.fieldnames or []):raise ValueError('2MASS Incomplete exposure table')
    best={}
    for r in rows:
        try:
            band=r['filter'].lower()
            if band not in ('j','h','k') or r['type']!=kind:continue
            hem=r['hemisphere']
            telescope,site=SITES[hem]
            if r['telname']!=telescope:continue
            day=r['ordate']
            if not re.fullmatch(r'\d{6}',day):continue
            ref=datetime.strptime(day,'%y%m%d').date()
            scan,frame=int(r['scanno']),int(r['coaddno'])
            if not (1<=scan<=999 and 1<=frame<=9999):continue
            filename=f'{band}i{scan:03}{frame:04}.fits.gz'
            if r['fname']!=filename:continue
            t=_mjd(r['ut_date'],r['ut'])
            if int(t)-(ref-MJD0).days not in (0,1):continue
            nx,ny=int(r['ns']),int(r['nl'])
            if not (nx==512 and 48<=ny<=1024):continue
            if not all(.98<abs(float(r['cdelt'+i]))*3600<1.02 for i in '12'):continue
            poly=[[float(r['ra'+i]),float(r['dec'+i])] for i in '1234']
            if not all(0<=a<=360 and abs(d)<=90 for a,d in poly):continue
            cx,cy=float(r['ra']),float(r['dec'])
            dx=abs((cx-x+180)%360-180)*math.cos(math.radians(y))
            dy=abs(cy-y)
            if not (dx<nx/7200+.002 and dy<ny/7200+.002):continue
            # Overlapping neighbouring Atlas tiles in the same sweep are
            # not distinct epochs. Prefer the nearest tile, then J, H, Ks.
            obs=f'2MASS:{day}{hem}:{scan:03}'
            score=(round(min(nx/7200-dx,ny/7200-dy),5),-'jhk'.index(band))
            if obs in best and score<=best[obs][0]:continue
            url=ROOT+f'data/twomass/{table}/{table}/{day}{hem}/s{scan:03}/image/'+filename
            # The nominal 6-frame integration describes the centre, not an
            # exact time for every row. Preserve that caveat in the inventory.
            params=(name,site,[x,y],obs,t,46.8 if f=='tm6' else 7.8,band,url,nx/7200,(nx*ny*4+28800)/1e6,poly)
            extra=dict(tile=(x,y,site),combined=6,nominal=True,orbit_safe=False,
                       scan=scan,refdate=day,tm_frame=frame,tm_type=kind,tm_size=[nx,ny],
                       tm_center=[cx,cy],survey=name)
            best[obs]=(score,params,extra)
        except (KeyError,TypeError,ValueError,OverflowError):continue
    for _,args,kwargs in best.values():add(*args,**kwargs)

def epoch(h,r):
    """Verify the lossless single-scan Atlas header before using its frame time."""
    def word(key):return str(h.get(key,'')).strip().lower()
    if (int(h['BITPIX'])!=-32 or int(h['NAXIS'])!=2 or
            [int(h['NAXIS1']),int(h['NAXIS2'])]!=r['tm_size']):
        raise ValueError('2MASS Image dimensions or pixel type mismatch')
    if (word('ORDATE').zfill(6)!=r['refdate'] or int(h['SCANNO'])!=r['scan']
            or word('TYPE')!=r['tm_type'] or word('FILTER')!=r['band']
            or word('TELNAME')!=('hopkins' if r['site']=='696' else 'ctio')):
        raise ValueError('2MASS Site, scan ID or band mismatch')
    if 'COADDNO' in h and int(h['COADDNO'])!=r['tm_frame']:raise ValueError('2MASS Mosaic frame ID mismatch')
    t=_mjd(word('UT_DATE').zfill(6),word('UT'))
    if abs(t-r['t'])*86400>1:raise ValueError('2MASS Observation time mismatch')
    from astropy.wcs import WCS
    from astropy.wcs.utils import proj_plane_pixel_scales
    w=WCS(h).celestial
    if not w.has_celestial or not all(.98<v*3600<1.02 for v in proj_plane_pixel_scales(w)):
        raise ValueError('2MASS Incorrect celestial coordinates or pixel scale')
    cx,cy=r['tm_center']
    px,py=w.all_pix2world([[(n-1)/2 for n in r['tm_size']]],0)[0]
    if not math.hypot(((px-cx+180)%360-180)*math.cos(math.radians(cy)),py-cy)<5/3600:
        raise ValueError('2MASS Image center differs from catalog')
    return t
