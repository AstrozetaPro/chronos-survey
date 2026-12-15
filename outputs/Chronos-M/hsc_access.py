"""User-run HSC PDR3 warp import. No account material is shared with the controller."""
from common import *
import io,tarfile,time,shutil,fcntl,tempfile
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
from astropy.wcs import WCS
import numpy as np
ENDPOINT='https://hsc-release.mtk.nao.ac.jp/das_cutout/pdr3/cgi-bin/cutout'
STATUS=WORK/'hsc-import.json'
RETRY=WORK/'hsc-last-rejected.tar'
# A detector-quality plane may itself contain IMAGE in its extension name.
# Classify veto tags first and never choose an arbitrary extension by order.
TAGS=('EXTNAME','EXTTYPE','HDUCLAS1','HDUCLAS2','HDUCLAS3','BTYPE')
META=('DATE-AVG','MJD-AVG','MJD-BEG','MJD-OBS','MJD-STR','DATE-BEG','DATE-OBS',
      'TIMESYS','EXPTIME','EXPOSURE','VISIT','FILTER')
def science(hd):
    candidates=[]
    for layer in hd:
        if not layer.is_image or not layer.shape or len(layer.shape)!=2:continue
        if min(layer.shape)<48 or max(layer.shape)>4096:continue
        tags=' '.join(str(layer.header.get(k,'')) for k in TAGS).upper()
        tokens=set(re.findall(r'[A-Z]+',tags))
        if any(k in tags for k in ('VARIANCE','MASK','WEIGHT','NOISE','ERROR','SIGMA','DQ','IVAR','BADPIX','QUALITY','COVERAGE','BACKGROUND','COADD')):continue
        if tokens & {'ERR','VAR','WGT','RMS','BPM','PSF','SNR','SKY','BKG','MSK','WHT','FLAG','FLAGS','UNCERT','UNCERTAINTY','INVVAR'}:continue
        floating=layer.header.get('BITPIX') in (-32,-64)
        name=str(layer.name).strip().upper()
        labels={'PRIMARY','IMAGE','SCI','SCIENCE','WARP','FLUX'}
        # Tile-compressed image HDUs default to COMPRESSED_IMAGE.
        named=name in labels or str(layer.header.get('EXTTYPE','')).strip().upper()=='IMAGE'
        known=tokens & labels and tokens <= labels|{'HSC','COMPRESSED','CALIBRATED','DATA'}
        if named or (floating and (not tags.strip() or known)):
            candidates.append(layer)
    if not candidates:raise ValueError('Missing WARP science plane')
    if len(candidates)!=1:raise ValueError('Multiple possible science planes. Review required')
    return candidates[0]
BASE=DATA/'hsc'
def epoch(h):
    scale=str(h.get('TIMESYS','UTC')).strip().lower()
    if scale not in ('utc','tai','tt'):raise ValueError('Unknown time system')
    sec=float(h.get('EXPTIME',h.get('EXPOSURE',0)))
    if not 0<sec<=3600:raise ValueError('Missing exposure duration')
    for key in ('MJD-AVG','DATE-AVG','MJD-BEG','DATE-BEG','MJD-OBS','MJD-STR','DATE-OBS'):
        if key not in h:continue
        v=h[key]
        if key.startswith('DATE') and 'T' not in str(v):continue
        t=Time(float(v),format='mjd',scale=scale) if key.startswith('MJD') else Time(v,scale=scale)
        mid=float(t.utc.mjd)+(0 if 'AVG' in key else sec/172800)
        if 56000<mid<70000:return mid,sec
    raise ValueError('Missing reliable visit time')
def add_frame(a,add):
    add('Subaru HSC','568',a['center'],'HSC:'+str(a['visit']),a['t'],a['sec'],a['band'],'',a['width'],a['bytes']/1e6,
        a['poly'],local_only=True,survey='HSC-SSP',rerun=a['rerun'])
def normalize(blob,path,visit,band,rerun):
    with fits.open(io.BytesIO(blob),memmap=False) as hd:
        plane=science(hd)
        h=plane.header.copy()
        for layer in (hd[0],plane) if plane is not hd[0] else (plane,):
            if ('CHECKSUM' in layer.header and layer.verify_checksum()!=1) or ('DATASUM' in layer.header and layer.verify_datasum()!=1):
                raise ValueError('FITS Checksum mismatch')
            if 'VISIT' in layer.header and int(layer.header['VISIT'])!=visit:raise ValueError('Visit ID mismatch')
            if 'FILTER' in layer.header:
                value=str(layer.header['FILTER']).strip().upper()
                standard=value.removeprefix('HSC-')
                if standard in ('I2','R2'):standard=standard[0]
                if standard!=band.removeprefix('HSC-'):raise ValueError('Band differs from archive label')
        for k in META:
            if k not in h and k in hd[0].header:h[k]=hd[0].header[k]
        if not WCS(h).has_celestial and WCS(hd[0].header).has_celestial:
            h.update(WCS(hd[0].header).celestial.to_header(relax=True))
        t,sec=epoch(h)
        w=WCS(h).celestial
        if not w.has_celestial or not np.isfinite(plane.data).mean()>.35:raise ValueError('Missing coordinates or too few valid pixels')
        ny,nx=plane.shape
        pix=np.linalg.norm(w.pixel_scale_matrix,axis=0)*3600
        if not np.all((pix>.14)&(pix<.19)):raise ValueError('HSC Unexpected pixel scale')
        center=[round(float(v),5) for v in w.all_pix2world([[(nx-1)/2,(ny-1)/2]],0)[0]]
        poly=w.calc_footprint(axes=(nx,ny)).tolist()
        if not np.isfinite(center).all() or not np.isfinite(poly).all():raise ValueError('Invalid sky coordinates')
        for k in ('CHECKSUM','DATASUM','BSCALE','BZERO','BLANK'):h.remove(k,ignore_missing=True,remove_all=True)
        h['VISIT']=visit
        h['FILTER']=band
        h['RERUN']=rerun
        fits.PrimaryHDU(plane.data.astype('f4'),h).writeto(path,checksum=True,output_verify='silentfix')
        return dict(visit=visit,band=band,rerun=rerun,t=t,sec=sec,center=center,poly=poly,
                    width=min(nx,ny)*.168/7200,bytes=path.stat().st_size)
def _same_frame(existing,staged):
    # Compare actual pixels and astrometry, not CHECKSUM (its comment contains
    # a timestamp). Leave the first file untouched on any conflict.
    with fits.open(existing,memmap=False) as left,fits.open(staged,memmap=False) as right:
        a,b=left[0],right[0]
        if a.verify_checksum()!=1 or a.verify_datasum()!=1:return False
        if a.header.get('VISIT')!=b.header.get('VISIT') or epoch(a.header)!=epoch(b.header):return False
        if a.header.get('RERUN',b.header['RERUN'])!=b.header['RERUN']:return False
        if a.shape!=b.shape or a.header.get('DATASUM')!=b.header.get('DATASUM'):return False
        if not np.array_equal(a.data,b.data,equal_nan=True):return False
        return WCS(a.header).celestial.to_header(relax=True)==WCS(b.header).celestial.to_header(relax=True)

def _commit(staged,db):
    import discovery as d
    # Never mutate the cached archive until regroup has atomically published it.
    next_db=dict(db)
    for key in ('rows','fields','jobs','queries'):next_db[key]=db[key].copy()
    rows=[row for _,_,row,_ in staged.values()]
    d.merge(next_db,('hsc',*rows[0]['center']),rows)
    links=[]
    try:
        for src,dest,_,_ in staged.values():
            if src is None:continue
            os.link(src,dest)  # refuses to replace an unrelated file
            links.append((src,dest))
        d.regroup(next_db)
    except Exception:
        for src,dest in links:
            if dest.exists() and src.samefile(dest):dest.unlink()
        raise

def ingest(stream,online=False):
    import discovery as d
    from collections import Counter
    db=archive()
    staged={};reasons=Counter();layouts=[];total=retained=duplicates=0
    BASE.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        tmp=Path(folder)
        retry_path=tmp/'retry.tar'
        try:
            with tarfile.open(fileobj=stream,mode='r|*') as tf,tarfile.open(retry_path,'w') as retry:
                for n,member in enumerate(tf):
                    total+=member.size
                    if n>=4096 or total>350*1024**2 or shutil.disk_usage(DATA).free<RESERVE+500*1024**2:raise ValueError('Import limit exceeded or insufficient disk space')
                    if not member.isfile():continue
                    m=re.fullmatch(r'(?:[^/]+/)*\d+-warps-(HSC-[GRIZY]|NB\d+)-\d+-(pdr3_[a-z_]+)/warp-(\d+)\.fits',member.name)
                    if not m or member.size>48*1024**2:reasons['Not a single visit or cutout too large']+=1;continue
                    band,rerun,visit=m.groups()
                    path=tmp/f'{n}.fits'
                    blob=tf.extractfile(member).read()
                    name='/'.join(member.name.split('/')[-2:])
                    try:
                        a=normalize(blob,path,int(visit),band,rerun)
                        r=d.parse(('hsc',*a['center']),[a])[0]
                        e='a_'+d.uid(r['field']+':'+r['obs'])
                        dest=BASE/(e+'.fits')
                        previous=staged[e][2] if e in staged else db['rows'].get(e)
                        if previous and any(previous.get(k)!=r.get(k) for k in ('name','obs','field','band','t','sec','rerun')):
                            raise ValueError('Conflicting metadata for this visit')
                        existing=(staged[e][0] or dest) if e in staged else dest
                        if existing.is_symlink():raise ValueError('Unknown local file ownership')
                        if existing.exists():
                            if not _same_frame(existing,path):raise ValueError('Local image differs from this visit')
                            path.unlink()
                            if previous:duplicates+=1
                            else:staged[e]=(None,dest,r,name)
                        else:staged[e]=(path,dest,r,name)
                    except (ValueError,KeyError,IndexError,OSError,TypeError,OverflowError,RuntimeError) as exc:
                        if isinstance(exc,OSError) and exc.errno is not None:raise
                        path.unlink(missing_ok=True)
                        reasons[str(exc)[:72] or type(exc).__name__]+=1
                        if str(exc)=='Missing WARP science plane' and len(layouts)<3:
                            # Header structure only, never dump arbitrary headers or pixel values.
                            with fits.open(io.BytesIO(blob),memmap=False) as rejected:
                                layout=[dict(shape=list(layer.shape or ()),bitpix=layer.header.get('BITPIX'),
                                    tags={k:str(layer.header[k])[:32] for k in TAGS if k in layer.header})
                                    for layer in rejected[:12] if layer.is_image]
                            if layout not in layouts:layouts.append(layout)
                        if online:
                            info=tarfile.TarInfo(name)
                            info.size=len(blob)
                            retry.addfile(info,io.BytesIO(blob))
                            retained+=1
                    if online and (n+1)%10==0:
                        save(STATUS,dict(time=now(),phase='reading',authenticated=True,accepted=len(staged),duplicates=duplicates,rejected=sum(reasons.values())))
            if staged:_commit(staged,db)
        except Exception:
            # Keep recoverable completed members from a broken transfer apart
            # from the last rejection archive. No partial queue is published.
            if online and (retained or staged) and retry_path.exists():
                with tarfile.open(retry_path,'a') as retry:
                    for path,_,_,name in staged.values():
                        if path:retry.add(path,arcname=name,recursive=False)
                retry_path.replace(RETRY.with_name('hsc-interrupted.tar'))
            raise
        if retained:retry_path.replace(RETRY)
    if staged:
        import priority
        priority.build(queue(),True)
    result=dict(time=now(),phase='finished',authenticated=True if online else None,retained=retained,accepted=len(staged),duplicates=duplicates,rejected=sum(reasons.values()),reasons=dict(reasons),layouts=layouts)
    save(STATUS,result)
    return result
def download(x,y,band,rerun,user,password):
    import urllib.request as net
    # No redirects. Credentials are given only to the official HTTPS service.
    class NoRedirect(net.HTTPRedirectHandler):
        def redirect_request(self,*args):return None
    mgr=net.HTTPPasswordMgrWithDefaultRealm()
    mgr.add_password(None,ENDPOINT,user,password)
    op=net.build_opener(NoRedirect(),net.HTTPBasicAuthHandler(mgr))
    header='#? rerun type filter tract ra dec sw sh image mask variance'
    row=f'{rerun} warp {band} any {x}deg {y}deg 0.012deg 0.012deg true false false'
    data=('--Boundary\r\nContent-Disposition: form-data; name="list"; filename="coordlist.txt"\r\n\r\n'+header+'\n'+row+'\r\n--Boundary--\r\n').encode()
    req=net.Request(ENDPOINT,data=data,headers={'Content-Type':'multipart/form-data; boundary="Boundary"'})
    return op.open(req,timeout=120)

# Local control channel carries status and FITS bytes only. Account details
# remain in the interactive terminal process, which cannot initiate a job.
import socket
CHANNEL=WORK/'hsc-once.sock'
from contextlib import contextmanager
@contextmanager
def channel(check,report,launch,preset):
    import subprocess,sys
    if preset:
        if preset not in ('G','R','I','Z','Y'):raise ValueError('Invalid preset')
        report(f'COSMOS Deep field · {preset} band. Waiting for Keychain access')
        # The worker inherits an already connected private socket. No secrets in argv or env.
        parent,child=socket.socketpair()
        with parent,child:
            code='import hsc_access as h,sys; h.preset_client(int(sys.argv[1]),sys.argv[2])'
            worker=subprocess.Popen([sys.executable,'-B','-c',code,str(child.fileno()),preset],
                pass_fds=(child.fileno(),),cwd=ROOT,stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            child.close()
            try:yield parent
            finally:
                parent.close()
                if worker.poll() is None:worker.terminate()
                try:worker.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    worker.kill()
                    worker.wait()
        return
    if CHANNEL.is_socket():CHANNEL.unlink()
    with socket.socket(socket.AF_UNIX,socket.SOCK_STREAM) as listener:
        listener.bind(str(CHANNEL))
        try:
            CHANNEL.chmod(0o600)
            listener.listen(1)
            listener.settimeout(.5)
            report('Opening Terminal. To cancel, press Control+C')
            if launch is None:
                subprocess.run(['open','-a','Terminal',str(ROOT.parents[1]/'ImportSubaruHSC.command')],check=True,timeout=10)
            else:launch()
            until=time.monotonic()+40
            while True:
                check()
                if time.monotonic()>until:raise TimeoutError('Could not open Terminal')
                try:conn,_=listener.accept();break
                except socket.timeout:pass
            CHANNEL.unlink(missing_ok=True)
            with conn:yield conn
        finally:CHANNEL.unlink(missing_ok=True)

def workbench(minimum,check,report,launch=None,preset=''):
    check()
    verified=None
    try:
        with channel(check,report,launch,preset) as conn:
            conn.settimeout(.5)
            def receive(n,deadline):
                while True:
                    check()
                    if time.monotonic()>deadline:raise TimeoutError('HSC Timed out')
                    try:return conn.recv(n)
                    except socket.timeout:pass
            if not preset:report('Confirm the field in Terminal. Saved credentials use Keychain. Timeout 5 min.')
            conn.sendall(b'P')
            ready=receive(1,time.monotonic()+300)
            if ready==b'K':raise ValueError('No usable Keychain entry. Run SetHSCAccount.command or choose Terminal mode')
            if ready!=b'R':raise InterruptedError('Sign-in canceled')
            check()
            save(STATUS,dict(time=now(),phase='request',authenticated=None))
            report('Requesting HSC images from the archive')
            conn.sendall(b'G')
            answer=receive(1,time.monotonic()+150)
            if answer==b'N':
                verified=False
                raise ValueError('HSC authentication failed (401). To update saved credentials, run SetHSCAccount.command again')
            if answer!=b'Y':raise ConnectionError('HSC No image archive returned')
            verified=True
            save(STATUS,dict(time=now(),phase='reading',authenticated=True))
            report('Authenticated. Receiving and verifying images')
            class Transfer:
                total=0
                start=None
                last=0
                def read(self,n):
                    data=receive(min(n,131072),time.monotonic()+130)
                    tick=time.monotonic()
                    if self.start is None:self.start=tick
                    self.total+=len(data)
                    if self.total>350*1024**2:raise ValueError('HSC Archive exceeds 350 MiB')
                    elapsed=tick-self.start
                    if elapsed>=20 and self.total<minimum*1048576*elapsed:
                        raise ValueError('HSC Transfer stopped. Sustained speed below the standard threshold')
                    if tick-self.last>=1:
                        self.last=tick
                        report(f'Received {self.total/1048576:.1f} MiB, Checking single-visit images')
                    return data
            return ingest(Transfer(),online=True)
    except Exception as exc:
        # The import history describes actual requests. Keep it when account
        # setup was cancelled or unavailable, before the worker received G.
        if locals().get('ready')==b'R':
            save(STATUS,dict(time=now(),phase='failed',authenticated=verified,error=type(exc).__name__))
        raise

def preset_client(fd,band):
    import hsc_keychain
    with socket.socket(fileno=fd) as conn:
        conn.settimeout(10)
        if conn.recv(1)!=b'P' or (WORK/'pause').exists():return
        try:account=hsc_keychain.access('read')
        except Exception:account=None
        if not account:
            conn.sendall(b'K')
            return
        send_request(conn,150.116,2.204,band,'pdr3_dud',*account)

def send_request(conn,x,y,band,rerun,user,pwd):
    try:
        conn.sendall(b'R')
        if conn.recv(1)!=b'G' or (WORK/'pause').exists():return
        try:resp=download(x,y,'HSC-'+band,rerun,user,pwd)
        except Exception as exc:
            conn.sendall(b'N' if getattr(exc,'code',0)==401 else b'E')
            raise
    finally:del pwd
    with resp:
        conn.sendall(b'Y')
        print('Authentication succeeded. See the dashboard for validation and import results.',flush=True)
        while not (WORK/'pause').exists():
            part=resp.read1(65536)
            if not part:break
            conn.sendall(part)

def main():
    import getpass,sys
    if len(sys.argv)>1:
        with (WORK/'engine.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            with Path(sys.argv[1]).open('rb') as f:result=ingest(f)
        print('Local archive verified',result['accepted'],'images, rejected',result['rejected'],'images')
        return
    with socket.socket(socket.AF_UNIX,socket.SOCK_STREAM) as conn:
        conn.settimeout(5)
        try:conn.connect(str(CHANNEL))
        except (FileNotFoundError,ConnectionRefusedError):
            print('No active HSC request. Select Include HSC before starting. No sign-in or download attempted.')
            return
        if conn.recv(1)!=b'P' or not sys.stdin.isatty():return
        print('The dashboard started an HSC request. Confirm the field and account to request images from HSC for one field, up to 350 MiB. Press Ctrl+C to skip.')
        print('official service',ENDPOINT)
        x,y=map(float,(input('field [150.116 2.204] ').strip() or '150.116 2.204').split())
        if not (0<=x<360 and abs(y)<85):raise ValueError('Coordinates out of range')
        band=input('band g r i z y [i] ').strip().upper() or 'I'
        if band not in list('GRIZY'):raise ValueError('Invalid band')
        rerun='pdr3_wide' if input('Press Enter for Deep or type w for Wide ').strip().lower()=='w' else 'pdr3_dud'
        if (WORK/'pause').exists():return
        import hsc_keychain
        try:saved=hsc_keychain.access('read')
        except Exception:
            print('Keychain entry unavailable. Sign in manually for this session.')
            saved=None
        if saved:
            user,pwd=saved
            del saved
            print('Using saved credentials for your HSC account.')
        else:
            user=input('HSC username ').strip()
            if not user:return
            pwd=getpass.getpass('HSC password (this session only, use SetHSCAccount.command to save it) ')
            if not pwd:return
        send_request(conn,x,y,band,rerun,user,pwd)
        print('Transfer finished.')
if __name__=='__main__':
    try:main()
    except BlockingIOError:print('Wait for the current dashboard task to finish.')
    except (KeyboardInterrupt,EOFError):print('Canceled.')
    except (BrokenPipeError,ConnectionResetError):print('Dashboard stopped receiving data.')
    except Exception as exc:print('HSC request ended',type(exc).__name__)
