"""Bounded, count-checked all-sky pointing lists for optional local checks.

Only reject tiles more than one degree away from any possible pointing.
The upstream tile queries use radii below 0.4 degree for these instruments.
Use done=2 exclusively for this reversible filter, never for a detection.
"""
from common import WORK
import csv,math,hashlib
import numpy as np

# Independent COUNT queries, with identical public archive cuts and one day
# of extra margin at either end. Missing or changed data fail open.
WINDOWS={}  # (provider, first MJD, last MJD) -> verified row count

def unit(coords):
    ra,dec=np.radians(coords).T
    return np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)))

def positions(path,f,n):
    coords=[]
    with path.open() as handle:
        rows=csv.DictReader(line for line in handle if not line.startswith('#'))
        if f=='wir' and 'position_bounds' not in (rows.fieldnames or []):raise ValueError()
        for r in rows:
            if f=='wir':
                a=r['position_bounds'].split()
                if a[0].lower()!='polygon' or len(a)<7 or len(a)%2!=1:raise ValueError()
                vertices=list(zip(map(float,a[1::2]),map(float,a[2::2])))
                if np.max(np.linalg.norm(unit(vertices)-unit(vertices)[0],axis=1))>.015:raise ValueError()
                coords.append(vertices[0])
            elif f=='esox':
                if not 0<float(r['s_fov'])<.8:raise ValueError()
                coords.append((float(r['s_ra']),float(r['s_dec'])))
            else:coords.append((float(r['ra']),float(r['dec'])))
    if len(coords)!=n or not all(0<=a<=360 and abs(d)<=90 for a,d in coords):raise ValueError()
    return coords

def apply(db,check=lambda:None):
    from scipy.spatial import cKDTree
    counts={}
    for (f,lo,hi),n in WINDOWS.items():
        check()
        path=WORK/'catalogue-checks'/f'window-{f}-{lo}-{hi}.csv'
        args=f,lo,hi
        cond='provider=? and lo>=? and hi<=?'
        key='window:'+str(args)
        try:stamp=hashlib.sha256(path.read_bytes()).hexdigest()
        except OSError:stamp=''
        if db.execute('select value from meta where key=?',(key,)).fetchone()!=(stamp,):
            db.execute('update tiles set done=0 where done=2 and '+cond,args)
            db.execute('insert or replace into meta values(?,?)',(key,stamp))
        try:coords=positions(path,f,n)
        except (ValueError,IndexError,TypeError,KeyError,OSError):continue
        if not coords:
            counts[args]=db.execute('update tiles set done=2 where done=0 and '+cond,args).rowcount
            continue
        tree=cKDTree(unit(coords))
        rows=db.execute('select rowid,ra,dec from tiles where done=0 and '+cond,args).fetchall()
        skipped=0
        for i in range(0,len(rows),8192):
            check()
            chunk=rows[i:i+8192]
            distance=tree.query(unit([(a,d) for _,a,d in chunk]))[0]
            far=[(row[0],) for row,r in zip(chunk,distance) if r>2*math.sin(math.radians(.5))]
            db.executemany('update tiles set done=2 where rowid=?',far)
            skipped+=len(far)
        counts[args]=skipped
    return counts
