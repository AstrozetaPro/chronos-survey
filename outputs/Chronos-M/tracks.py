"""Link registered detections across the whole mosaic, then fit and vet single-night tracks."""
import subprocess
import struct
import sys
import numpy as np
from scipy.spatial import cKDTree
from common import ROOT, WORK, RESULT, LOCAL, SCALE, CENTER, now, save, source_file,chip_count,ztf,ZCENTER,ZSCALE
from catalog import identify
from common import frame as field_frame,external,station,product
from vetting import background

def compile_engine():
    binary=WORK/'link'
    code=ROOT/'link.cpp'
    if not binary.exists() or code.stat().st_mtime>binary.stat().st_mtime:
        new=WORK/'link.new'
        subprocess.run(['clang++','-O3','-std=c++17',str(code),'-o',str(new)],check=True)
        new.replace(binary)
    return binary

def pack(ids,dest,ref):
    frames=[]
    inventory=[]
    times=[]
    for exp in ids:
        parts=[]
        for chip in range(chip_count(exp)):
            with np.load(source_file(exp,chip)) as z:
                points=z['sources']
                t=float(z['mjd'])
                inventory.append(dict(exp=exp,ccd=chip,peaks=len(points),rms=round(float(z['rms']),4),
                    gaia=int(z['gaia']),parent=int(z.get('parent',0)),references=int(z.get('reference_count',z['gaia'])),
                    masked=int(z['masked']),infobits=int(z.get('infobits',0))))
                parts.append(np.c_[points[:,:3],np.full(len(points),chip),points[:,3:5],np.ones(len(points))])
        frames.append(np.vstack(parts).astype('f4'))
        times.append(t)
    times=np.array(times)
    if ref is None:ref=round(float(np.mean(times)),6)
    if not np.all(np.diff(times)>0):raise ValueError("Duplicate or unordered timestamps. Check images")
    hours=24*(times-ref)
    trees=[cKDTree(frame[:,:2]) for frame in frames]
    with dest.open('wb') as stream:
        stream.write(struct.pack('=i',len(frames)))
        for t,frame in zip(hours,frames):
            fixed=np.zeros(len(frame),dtype=int)
            for tree in trees:
                fixed+=tree.query(frame[:,:2],distance_upper_bound=.75)[0]<.75
            frame[:,6]=fixed<(len(frames)+1)//2
            stream.write(struct.pack('=di',t,len(frame)))
            frame.tofile(stream)
    return frames,times,hours,ref,inventory

def vet(path,frames,times,hours,ref,ids):
    center,scale=field_frame(ids[0])
    candidates=[]
    stripe=external(ids[0]) and station(ids[0])=='645'
    with path.open() as stream:
        for line in stream:
            left,right,*indices=map(int,line.split())
            js=np.flatnonzero(np.array(indices)>=0)+left
            obs=np.array([frames[j][indices[j-left]] for j in js],dtype=float)
            drift=(obs[:,5]-744)*.0263 if stripe else np.zeros(len(js))
            model=np.c_[np.ones(len(js)),hours[js]+drift/3600]
            origin,speed=np.linalg.lstsq(model,obs[:,:2],rcond=None)[0]
            residual=np.linalg.norm(obs[:,:2]-origin-np.outer(model[:,1],speed),axis=1)
            if stripe:
                if len(js)!=5 or not 60<=np.linalg.norm(speed)<=180 or np.min(obs[:,2])<5:continue
                if np.max(residual)>.5 or np.mean(residual**2)>.30**2:continue
            elif not .7<=np.linalg.norm(speed)<=95 or np.median(obs[:,2])<=5:continue
            elif (residual<.75).sum()<6 or np.mean(residual**2)>.45**2:continue
            if (obs[:,6]>0).sum()<5:continue
            if np.ptp(hours[js])*np.linalg.norm(speed)<2.2:continue
            # Reject pixels stuck in the detector frame across the dither pattern.
            if len(set((int(p[3]),round(p[4]/3),round(p[5]/3)) for p in obs))<(3 if stripe else 5):continue
            candidates.append((origin,speed,residual,obs,js))
    result=[]
    accepted=[]
    for origin,speed,residual,obs,js in sorted(candidates,key=lambda x:(-len(x[2]),np.mean(x[2]**2))):
        if any(np.linalg.norm(origin-p)<2 and np.linalg.norm(speed-v)<3 for p,v in accepted):continue
        accepted.append((origin,speed))
        ra,dec=origin/scale+center
        measurements=[]
        for j,p,err in zip(js,obs,residual):
            a,d=p[:2]/scale+center
            measurements.append(dict(exposure=ids[j],ccd=int(p[3]),mjd=float(times[j]+((p[5]-744)*.0263/86400 if stripe else 0)),ra=a,dec=d,
                x=round(p[4],2),y=round(p[5],2),response=round(p[2],2),error_as=round(float(err),3)))
        result.append(dict(ra=ra,dec=dec,east=speed[0],north=speed[1],ref_mjd=ref,hits=len(js),
           rms_as=round(float(np.sqrt(np.mean(residual**2))),3),status='pending',observations=measurements))
    return result

def link(key,ids,report,stop):
    sky=WORK/f'{key}.bin'
    hits=WORK/f'{key}.hits'
    ref=None
    frames,times,hours,ref,inventory=pack(ids,sky,ref)
    stripe=external(ids[0]) and station(ids[0])=='645'
    if stripe and (len(ids)!=5 or {product(e)['band'] for e in ids}!=set('ugriz')):raise ValueError('SDSS Scan missing a band')
    total=1 if stripe else (len(ids)-5)*(len(ids)-4)//2
    count=0
    with subprocess.Popen([str(compile_engine()),str(sky),str(hits)]+(['stripe82'] if stripe else []),stdout=subprocess.PIPE,text=True) as proc:
        for line in proc.stdout:
            _,_,tested=map(int,line.split())
            count+=1
            report(count,total,tested)
            if stop():
                proc.terminate()
                return None
        if proc.wait() or count!=total:raise RuntimeError('linking interrupted')
    rows=vet(hits,frames,times,hours,ref,ids)
    if stripe:
        for row in rows:row.update(short_scan=True)
    sky.unlink(missing_ok=True)
    return dict(batch=key,ids=ids,ref_mjd=ref,images=inventory,tested=tested,tracks=rows,updated=now())

def classify(record):
    background(record)
    passed=[row for row in record['tracks'] if row['status']=='pending']
    if passed:
        if external(record['ids'][0]):
            e=record['ids'][0]
            if any(product(i).get('combined',1)>1 or not product(i).get('orbit_safe',True) for i in record['ids']):
                for row in passed:row.update(status='ambiguous',nearest='Short coadd. Check individual exposures',distance_as=None,velocity_delta=None)
            elif station(e)=='C51':
                # No reliable spacecraft parallax in a ground-based catalogue lookup.
                for row in passed:row.update(status='ambiguous',nearest='Spacecraft observation needs review',distance_as=None,velocity_delta=None)
            else:identify(passed,record['ref_mjd'],False,field_frame(e)[0],station(e))
        else:identify(passed,record['ref_mjd'],ztf(record['ids'][0]))
    record['finished']=now()
    save(RESULT/(record['batch']+'.json'),record)

if __name__=='__main__':
    for key,ids in LOCAL.items():
        def report(i,n,tests):
            print(key,i,n,tests,flush=True)
        record=link(key,ids,report,lambda:False)
        save(WORK/(key+'.pending.json'),record)
        classify(record)
        print(key,len(record['tracks']),flush=True)
