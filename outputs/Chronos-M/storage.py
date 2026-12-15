"""Commit evidence before releasing only the raw files actually acquired by this worker."""
from common import *
from collections import defaultdict
import inventory as inv
import shutil,hashlib

def fingerprint(p):
    st=p.lstat()
    if not p.is_file() or p.is_symlink() or st.st_nlink!=1 or p.parent!=DATA or DATA.is_symlink():
        raise ValueError('Cannot verify ownership of this image')
    return st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns

def acquired(k,e,p,protect=''):
    # A batch key can reappear after a different set of exposures was planned.
    # Do not let old exception metadata buy it another storage slot.
    parked=load(FAULTS,{})
    if k in parked and k not in active():
        parked.pop(k)
        save(FAULTS,parked)
    with inv.db() as c:
        c.execute('insert or replace into files values(?,?,?,?,?,?,?,?,?)',
                  (str(e),k,p.name,*fingerprint(p),'active',protect))
        c.execute('update product set downloaded=1,location=? where id=?',(str(p.relative_to(ROOT.parent)),str(e)))
        c.execute('insert into events values(?,?,?,?,?)',(str(e),now(),'download',p.stat().st_size,k))

def active():
    with inv.db() as c:
        jobs={row[0] for row in c.execute("select distinct batch from files where state='active'")}
    for marker in WORK.glob('*.owner.json'):
        obj=load(marker,{})
        if obj.get('batch') and (WORK/obj['part']).is_file():jobs.add(obj['batch'])
    return jobs

# All downloads remain serial. A small, bounded exception for failures ensures
# one bad batch need not consume the last normal slot for the entire round.
PARK_LIMIT=1024**3
FAULT_LIMIT=4*1024**3
FAULT_GROUPS=3
FAULTS=WORK/'parked-faults.json'
def active_sizes():
    with inv.db() as c:
        sizes=dict(c.execute("select batch,sum(size) from files where state='active' group by batch"))
    for marker in WORK.glob('*.full.owner.json'):
        obj=load(marker,{})
        part=marker.with_suffix('').with_suffix('.part')
        if obj.get('batch') and obj.get('part')==part.name:
            try:sizes[obj['batch']]=sizes.get(obj['batch'],0)+part.stat().st_size
            except FileNotFoundError:pass
    return sizes

def park(key,reason):
    sizes=active_sizes()
    parked={k:v for k,v in load(FAULTS,{}).items() if k in sizes}
    if key in sizes:parked[key]=dict(time=now(),reason=str(reason)[:300])
    if parked or FAULTS.exists():save(FAULTS,parked)

def capacity(active_jobs):
    if len(active_jobs)<2:return True
    sizes=active_sizes()
    regular=set(active_jobs)
    budget=FAULT_LIMIT
    faults=set(load(FAULTS,{})) & regular & sizes.keys()
    for key in sorted(faults,key=sizes.get,reverse=True)[:FAULT_GROUPS]:
        if sizes[key]<=budget:
            budget-=sizes[key]
            regular.remove(key)
    if len(regular)<2:return True
    return len(regular)==2 and sum(sizes.get(k,0) for k in regular)<=PARK_LIMIT

def partial_owners():
    owners={}
    for marker in WORK.glob('*.full.owner.json'):
        part=marker.with_suffix('').with_suffix('.part')
        obj=load(marker,{})
        if obj.get('part')==part.name and part.is_file() and obj.get('batch'):
            owners[part.name[:-len('p.full.part')]]=obj['batch']
    return owners

def local_job(k,ids):
    return ((WORK/(k+'.pending.json')).exists() or (RESULT/(k+'.json')).exists()
            or all(path_for(e).is_file() for e in ids))

def cuts(k,e,regions):
    from astropy.io import fits
    import numpy as np
    folder=ROOT/'cutouts'/k
    folder.mkdir(parents=True,exist_ok=True)
    with fits.open(path_for(e)) as hd:
        for (chip,x,y),names in regions.items():
            original_y=y
            if external(e) and station(e) in ('W91','X11','309','809'):
                from imaging import native_plane
                h,y=native_plane(hd,e,chip,y)
            else:h=hd[chip+1 if chip_count(e)>1 else 0]
            height,width=h.shape
            if not (0<=x<width and 0<=y<height):raise ValueError('Candidate pixel position out of bounds')
            left,top=max(0,x-48),max(0,y-48)
            image=h.section[top:y+49,left:x+49].copy()
            header=h.header.copy()
            if external(e) and station(e) in ('W91','X11','309','809'):
                from imaging import image_header
                header=image_header(hd,h,product(e))
                header['SRCEXT']=hd.index_of(h)
            for card in ('CHECKSUM','DATASUM','BSCALE','BZERO','BLANK'):
                header.remove(card,ignore_missing=True,remove_all=True)
            for i,v in enumerate((left,top),1):
                key='CRPIX'+str(i)
                if key in header:header[key]-=v
            header['SRCID']=str(e)
            header['SRCCHIP']=chip
            header['SRCX0']=left
            header['SRCY0']=top
            header['TARGETS']=','.join(sorted(names))
            dst=folder/f'{e}-{chip:02}-{x}-{original_y}.fits'
            tmp=WORK/(dst.name+'.cut.part')
            fits.PrimaryHDU(image,header).writeto(tmp,checksum=True,overwrite=True,output_verify='silentfix')
            with fits.open(tmp,checksum=True) as test:
                if test[0].verify_checksum()!=1 or not np.array_equal(image,test[0].data,equal_nan=True):
                    raise ValueError('Cutout verification failed')
            tmp.replace(dst)
            yield dict(file=dst.name,exposure=e,ccd=chip,x=x,y=original_y,targets=sorted(names),size=dst.stat().st_size)

def finalize(k,ids,check,report):
    import numpy as np
    record=load(RESULT/(k+'.json'))
    summary=load(RESULT/(k+'.summary.json'))
    if not record or not summary or record['ids']!=ids or summary['ids']!=ids or not record.get('finished'):
        raise ValueError('Missing valid measurements. Keeping images')
    if not any(g['key']==k for g in load(ROOT/'dashboard.json',{})['batches']):raise ValueError('Waiting for summary')
    if k in LOCAL and not active():return
    follow=load(ROOT/'followup'/(k+'.json'),{})
    if '-follow' in k and not follow:raise ValueError('Missing targeted check file')
    regions=defaultdict(lambda:defaultdict(set))
    def add(e,o,name):
        if e not in ids:raise ValueError('Measurement does not match the original image')
        regions[e][int(o['ccd']),int(round(o['x'])),int(round(o['y']))].add(name)
    from screening import rescue_ids
    keep=rescue_ids(record)
    for i,t in enumerate(record['tracks']):
        if t['status']=='pending':raise ValueError('Track awaiting verification')
        if t['status'] in ('review','ambiguous','weak') or i in keep:
            for o in t['observations']:add(o['exposure'],o,f'{k}-{i+1:04}')
    for r in follow.get('measurements',[]):
        if r['status']=='positional_lead':
            for peak in r.get('pixels') or [r]:add(r['exposure'],peak,r['candidate'])
    with inv.db() as c:
        own={r[0]:r[1:] for r in c.execute("select id,path,dev,inode,size,modified,reason from files where batch=? and state='active'",(k,))}
    manifest=ROOT/'cutouts'/k/'manifest.json'
    saved=[]
    for i,e in enumerate(ids):
        check()
        report(f'Checking cache and candidate cutouts {i+1}/{len(ids)}')
        for chip in range(chip_count(e)):
            with np.load(source_file(e,chip)) as a:
                if a['sources'].ndim!=2 or a['sources'].shape[1]<5 or not math.isfinite(float(a['mjd'])):raise ValueError('Incomplete cache')
        if str(e) in own:
            row=own[str(e)]
            p=path_for(e)
            if p.name!=row[0] or fingerprint(p)!=row[1:5]:raise ValueError('Original image changed. Cleanup stopped')
        if regions[e] and path_for(e).exists():
            if shutil.disk_usage(DATA).free<RESERVE+len(regions[e])*100000:raise OSError('Insufficient space for cutouts')
            saved.extend(cuts(k,e,regions[e]))
        elif regions[e] and not manifest.exists():raise ValueError('Candidate image missing')
    if saved:
        manifest.parent.mkdir(parents=True,exist_ok=True)
        save(manifest,saved)
        if load(manifest)!=saved:raise ValueError('Cutout manifest verification failed')
    check()
    with inv.db() as c:
        for e in ids:
            c.execute('update product set processed=1,verified=1 where id=?',(str(e),))
        for i,t in enumerate(record['tracks']):
            if t['status'] in ('review','ambiguous','weak') or i in keep:
                for o in t['observations']:inv.audit(c,o['exposure'],f'{k}-{i+1:04}',0,t['status'],k)
        c.execute("insert or replace into batches values(?,?,?,?)",(k,json.dumps(ids),'verified',now()))
    # The verified row doubles as a restart journal. No deletion before this commit.
    return release(k)

def release(k):
    freed=kept=0
    with inv.db() as c:
        row=c.execute("select data from batches where batch=? and state='verified'",(k,)).fetchone()
        if not row:return 0,0
        verified={str(e) for e in json.loads(row[0])}
        for e,name,dev,ino,size,mtime,why in c.execute("select id,path,dev,inode,size,modified,reason from files where batch=? and state='active'",(k,)).fetchall():
            p=DATA/name
            if why or e not in verified:
                kept+=1
                c.execute("update files set state='protected',reason=? where id=?",
                          (why or 'Image predates the latest plan. Results unverified',e))
                continue
            if p.exists() or p.is_symlink():
                if p!=path_for(int(e) if e.isdigit() else e) or fingerprint(p)!=(dev,ino,size,mtime):
                    raise ValueError('File identity changed. Keeping original')
                p.unlink()
            freed+=size
            c.execute("update files set state='released' where id=?",(e,))
            c.execute("update product set location='' where id=?",(e,))
            c.execute("insert into events values(?,?,?,?,?)",(e,now(),'released',size,k))
        c.execute("update batches set state='complete',updated=? where batch=?",(now(),k))
    return freed,kept

def resume(check,report):
    failed={}
    with inv.db() as c:
        verified=[r[0] for r in c.execute("select batch from batches where state='verified'")]
    for k in sorted(set(verified)|active()):
        check()
        try:
            if k in verified:release(k)
            elif (RESULT/(k+'.summary.json')).is_file():
                from summary import rebuild
                rebuild()
                finalize(k,load(RESULT/(k+'.json'))['ids'],check,report)
        except Exception as exc:
            check()  # propagate an actual manual pause
            if shutil.disk_usage(DATA).free<RESERVE:raise
            park(k,exc)
            failed[k]=str(exc)
    return failed
