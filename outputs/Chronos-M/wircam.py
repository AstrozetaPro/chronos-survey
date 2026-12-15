"""CADC CFHT calibrated WIRCam images. Only individual 2D detector planes."""
import io,csv,math,re
from urllib.parse import urlencode
BASE='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca'
NAMES=('WIRCam',)
FIELDS=((333.884,-17.734),(36.49,-4.5),(150.1163,2.204),(214.86,52.68),(54.7,-11.9))
COLS='o.instrument_name,o.proposal_id,o.target_name,p.productID,p.time_bounds_lower,p.time_bounds_upper,p.time_exposure,p.time_dimension,p.energy_bandpassName,p.position_bounds'
def endpoint(f,x,y,*dates):
    if f!='wir' or not (0<=x<360 and abs(y)<85):raise ValueError('WIRCam Invalid field')
    q=f"SELECT TOP 1800 {COLS} FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID WHERE o.collection='CFHT' AND o.instrument_name='WIRCam' AND p.productID LIKE '%p' AND p.time_dimension=1 AND p.time_exposure>=5 AND 1=CONTAINS(POINT('ICRS',{x},{y}),p.position_bounds)"
    if dates:q+=f" AND p.time_bounds_lower BETWEEN {float(dates[0])-1} AND {float(dates[1])+1}"
    return BASE+'/argus/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q+' ORDER BY p.time_bounds_lower'))
def parse(f,x,y,b,add):
    tab=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if not {k.split('.')[1] for k in COLS.split(',')}<=set(tab.fieldnames or []):raise ValueError('WIRCam Missing required catalog fields')
    for i,r in enumerate(tab):
        if i>=1799:raise ValueError('WIRCam Search limit reached. Narrow the field or time window')
        try:
            pid=r['productID']
            if not re.fullmatch(r'[0-9]{5,9}p',pid) or r['instrument_name']!='WIRCam' or int(r['time_dimension'])!=1:continue
            start,end,sec=map(float,(r['time_bounds_lower'],r['time_bounds_upper'],r['time_exposure']))
            if not (5<=sec<=1800 and abs((end-start)*86400-sec)<1):continue
            raw=r['position_bounds'].split()
            if raw[0].lower()!='polygon' or len(raw)<7 or not len(raw)%2:continue
            vals=list(map(float,raw[1:]))
            poly=list(zip(vals[::2],vals[1::2]))
            if any(not(0<=a<=360 and abs(d)<90) for a,d in poly):continue
            band=r['energy_bandpassName'].split('.')[0].strip()
            if not re.fullmatch('[A-Za-z0-9_+-]{1,22}',band):continue
            # The CADC identifier describes the full 4-chip image, independent of the query tile.
            add('WIRCam','T14',[x,y],'WIRCam:'+pid,(start+end)/2,sec,band,
                BASE+'/data/pub/CFHT/'+pid+'.fits.fz',.18,35,poly,4,archive_id=pid,
                project=r['proposal_id'],tile=(x,y),survey='CFHT WIRCam',wir_filter=band)
        except (ValueError,IndexError,TypeError,OverflowError):continue

def header(hd,plane):
    h=plane.header.copy()
    for k in ('EXPNUM','CMPLTEXP','MJD-OBS','MJDATE','EXPTIME','INSTRUME','FILTER','TIMESYS'):
        if k not in h and k in hd[0].header:h[k]=hd[0].header[k]
    return h

def epoch(h,r):
    if not str(h.get('INSTRUME','')).strip().upper().startswith('WIRCAM'):raise ValueError('Unexpected WIRCam camera')
    if int(h['EXPNUM'])!=int(r['archive_id'][:-1]):raise ValueError('WIRCam Exposure ID mismatch')
    if int(h.get('CMPLTEXP',1))!=1 or int(h.get('NAXIS',2))!=2:raise ValueError('WIRCam Multiple-read data cube')
    if str(h.get('TIMESYS','UTC')).strip().upper() not in ('UTC','UT'):raise ValueError('WIRCam Time scale mismatch')
    start=float(h.get('MJD-OBS',h.get('MJDATE','nan')))
    sec=float(h['EXPTIME'])
    t=start+sec/172800
    if not (abs(sec-r['sec'])<=.5 and abs(t-r['t'])*86400<1.5):raise ValueError('WIRCam Single-exposure epoch mismatch')
    return t

def validate(hd,r):
    from astropy.wcs import WCS
    import numpy as np
    if len(hd)!=5 or any(not a.is_image or a.shape!=(2048,2048) for a in hd[1:]):raise ValueError('WIRCam Expected four single-plane 2048 × 2048 detectors')
    for a in hd[1:]:
        h=header(hd,a)
        epoch(h,r)
        w=WCS(h).celestial
        if not w.has_celestial or not np.all(np.abs(3600*np.linalg.norm(w.pixel_scale_matrix,axis=0)-.307)<.035):
            raise ValueError('WIRCam Astrometric calibration mismatch')
        a.section[-1:,-1:]
