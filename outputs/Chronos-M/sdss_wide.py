"""Single-epoch SDSS DR17 imaging beyond Stripe 82, from the CAS Field table.

The ugriz TAI timestamps are per-filter row-zero times, not the field number
or a common epoch. As with the Stripe 82 adapter, the frame header is checked
again after download and individual centroids get a row-dependent correction.
"""
import csv
import io
import math
from urllib.parse import urlencode

from wide_archive import SAS

SD='SDSS DR17 Wide'
NAMES=(SD,)
FIELDS=((150.1163,2.204),(185.,0.),(213.41,54.95),(180.,0.),(169.,5.),
        (160.,8.),(140.,14.),(135.,16.),(130.,18.),(200.,-3.))
CAS='https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?'
BANDS='ugriz'
COLS=('run','rerun','camcol','field','quality','ra','dec','ramin','ramax','decmin','decmax',
      'mjd_u','mjd_g','mjd_r','mjd_i','mjd_z')
LIMIT=1000

def endpoint(f,x,y,*dates):
    """One bounded metadata call, including all five filter times and sky bounds."""
    x,y=float(x),float(y)
    if f!='sdwide' or not (0<=x<=360 and abs(y)<85):raise ValueError('SDSS Invalid wide-field query')
    x%=360
    # Include the half-diagonal of rotated SDSS frames and the search tile.
    radius=.22 if dates else .33
    dra=radius/math.cos(math.radians(abs(y)+radius))
    lo,hi=(x-dra)%360,(x+dra)%360
    ra=f'f.ra BETWEEN {lo:.9f} AND {hi:.9f}' if lo<hi else f'(f.ra>={lo:.9f} OR f.ra<={hi:.9f})'
    columns=','.join('f.'+k for k in COLS)
    q=(f'SELECT TOP {LIMIT+1} {columns},r.stripe FROM Field f JOIN Run r '
       'ON r.run=f.run AND r.rerun=f.rerun WHERE f.rerun=301 AND r.stripe<>82 '
       'AND f.run>0 AND f.run<100000 AND f.quality IN (2,3) '
       f'AND f.dec BETWEEN {y-radius:.9f} AND {y+radius:.9f} AND {ra}')
    if dates:
        start,end=map(float,dates)
        if not (math.isfinite(start) and math.isfinite(end) and start<=end):raise ValueError('SDSS Invalid observing window')
        # UTC filter is deliberately generous around midnight and scan boundaries.
        q+=f' AND f.mjd_r BETWEEN {start-1:.8f} AND {end+1:.8f}'
    return CAS+urlencode(dict(cmd=q,format='csv'))

def _field(r):
    run,rerun,cam,num,quality,stripe=(int(r[k]) for k in ('run','rerun','camcol','field','quality','stripe'))
    if (rerun!=301 or stripe==82 or quality not in (2,3) or not 0<run<100000
            or not 1<=cam<=6 or not 0<=num<=9999):return
    ra,dec,west,east,south,north=(float(r[k]) for k in COLS[5:11])
    if not (0<=ra<360 and abs(dec)<85 and -90<south<dec<north<90 and .12<north-south<.32):return
    # Conservative archive bounds, not an exact rotated detector polygon.
    west=ra+(west-ra+180)%360-180
    east=ra+(east-ra+180)%360-180
    if not (west<ra<east and .12<(east-west)*math.cos(math.radians(dec))<.32):return
    poly=[[west%360,south],[east%360,south],[east%360,north],[west%360,north]]
    t=[float(r['mjd_'+b]) for b in BANDS]
    if not all(50800<v<55100 for v in t):return
    seq=[t[BANDS.index(b)] for b in 'riuzg']
    if not all(69<(b-a)*86400<74 for a,b in zip(seq,seq[1:])):return
    return (run,cam,num),stripe,quality,[round(ra,6),round(dec,6)],poly,t

def parse(f,x,y,b,add):
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download=False
    if f!='sdwide':raise ValueError('SDSS Unknown wide-field catalog')
    lines=[s for s in b.decode('utf-8-sig').splitlines() if s.strip() and not s.startswith('#')]
    if not lines:raise ValueError('SDSS Missing wide-field catalog header')
    reader=csv.DictReader(io.StringIO('\n'.join(lines)))
    reader.fieldnames=[s.strip().lower() for s in reader.fieldnames]
    if not set(COLS+('stripe',)).issubset(reader.fieldnames):raise ValueError('SDSS Missing wide-field catalog columns')
    fields={}
    for i,r in enumerate(reader):
        if i>=LIMIT:raise ValueError('SDSS Catalog limit reached. Narrow the search window')
        try:item=_field(r)
        except (TypeError,ValueError,OverflowError):continue
        if item is None:continue
        key=item[0]
        if key in fields and item!=fields[key]:raise ValueError('SDSS Conflicting scan metadata')
        fields[key]=item
    if not fields:return
    times=Time([v[-1] for v in fields.values()],format='mjd',scale='tai').utc.mjd
    for ((run,cam,num),stripe,quality,center,poly,_),ts in zip(fields.values(),times):
        for band,t in zip(BANDS,ts):
            ident=f'frame-{band}-{run:06}-{cam}-{num:04}'
            url=SAS+f'frames/301/{run}/{cam}/{ident}.fits.bz2'
            add(SD,'645',center,ident,float(t)+744*.0263/86400,53.907456,band,url,.08,13.,poly,
                quality=quality,tile=f'{run}:{cam}:{num}',scan=run,camcol=cam,number=num,
                stripe=stripe,survey=SD,footprint_type='field_bounds')
