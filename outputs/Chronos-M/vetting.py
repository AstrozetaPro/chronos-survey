"""Reject repeated static sources and chance links. Keep all scores for audit."""
import numpy as np
from common import frame
from scipy.spatial import cKDTree
from common import CENTER, SCALE, source_file,chip_count,ztf,ZCENTER,ZSCALE

def background(record):
    rows=record['tracks']
    if not rows:return
    positions=np.array([[p['ra'],p['dec']] for row in rows for p in row['observations']])
    center,scale=frame(record['ids'][0])
    xy=(positions-center)*scale
    times=np.array([p['mjd'] for row in rows for p in row['observations']])
    speed=np.repeat([np.hypot(row['east'],row['north']) for row in rows],[row['hits'] for row in rows])
    repeats=np.zeros(len(times),int)
    controls=np.zeros(len(times),int)
    for exp in record['ids']:
        sources=[]
        for chip in range(chip_count(exp)):
            with np.load(source_file(exp,chip)) as file:
                sources.append(file['sources'][:,:2])
                t=float(file['mjd'])
        dist=cKDTree(np.vstack(sources)).query(xy,distance_upper_bound=50)[0]
        far=np.abs(t-times)*24*speed>2.2
        controls+=far & np.isfinite(dist)
        repeats+=far & (dist<1.6)
    start=0
    for row in rows:
        end=start+row['hits']
        usable=controls[start:end]>=2
        clean=usable & (repeats[start:end] <= .2*controls[start:end])
        row['clean']=int(clean.sum())
        signal=np.array([p['response'] for p in row['observations']])
        row['response_ratio']=round(float(np.percentile(signal,90)/np.percentile(signal,10)),2)
        for obs,c,r in zip(row['observations'],controls[start:end],repeats[start:end]):
            obs.update(off_frames=int(c),off_matches=int(r))
        start=end
        if row['clean']<(5 if row.get('short_scan') else 6) or row['response_ratio']>4:
            row['status']='background'
        elif row.get('short_scan') and row['hits']==5:
            row['status']='pending'
        elif row['hits']<max(6,int(np.ceil(.62*len(record['ids'])))) or row['rms_as']>.40:
            row['status']='weak'
        else:
            row['status']='pending'
