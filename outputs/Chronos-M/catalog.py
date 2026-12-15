from common import DATA,WORK,CENTER,SCALE,ZCENTER
import subprocess
import numpy as np
from astropy.coordinates import SkyCoord

def catalog(mjd,is_ztf=False,center=None,station=None,offline=False):
    ra,dec=ZCENTER if is_ztf else CENTER
    obs="I41" if is_ztf else "T14"
    dest=DATA/(('skybot-ztf-' if is_ztf else 'skybot-')+f'{mjd:.6f}.txt')
    if center is not None:
        ra,dec=center
        obs=station
        dest=DATA/f'skybot-{obs}-{ra:.5f}-{dec:.5f}-{mjd:.6f}.txt'
    if not dest.exists():
        if offline:raise FileNotFoundError(dest)
        url=('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?'
            f'-ep={mjd+2400000.5:.7f}&-ra={ra}&-dec={dec}&-rd=0.9&-loc={obs}&-mime=text&-output=all&-filter=0')
        tmp=WORK/(dest.name+'.part')
        subprocess.run(['curl','-fsSL','--connect-timeout','12','--max-time','50','--retry','1','-o',str(tmp),url],check=True)
        if not tmp.read_text().startswith('# Flag: 1'):
            raise ValueError("SkyBoT did not return a usable catalog")
        tmp.replace(dest)
    rows=[[field.strip() for field in line.split('|')] for line in dest.read_text().splitlines()
          if not line.startswith('#') and '|' in line]
    if not rows:raise ValueError("Empty SkyBoT response")
    coords=SkyCoord([v[2] for v in rows],[v[3] for v in rows],unit=('hourangle','deg'))
    return rows,coords

def identify(tracks,ref,is_ztf=False,center=None,station=None,offline=False):
    rows,coords=catalog(ref,is_ztf,center,station,offline=offline)
    velocities=np.asarray([row[8:10] for row in rows],float)
    uncertainty=np.asarray([row[6] for row in rows],float)
    for row in tracks:
        coord=SkyCoord(row['ra'],row['dec'],unit='deg')
        distance=coords.separation(coord).arcsec
        dv=np.linalg.norm(velocities-[row['east'],row['north']],axis=1)
        match=(distance<=np.clip(3*uncertainty,6,12))&(dv<4)
        i=int(np.argmin(np.where(match,distance,np.inf)) if match.any() else np.argmin(distance))
        if match.any():status='known'
        elif (distance<np.clip(5*uncertainty,25,120)).any():status='ambiguous'
        else:status='review'
        row.update(status=status,nearest=rows[i][1],distance_as=round(float(distance[i]),2),
                   velocity_delta=round(float(dv[i]),2))
