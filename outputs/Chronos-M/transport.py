"""Speed gate on aggregate throughput. In-order, bounded parallel range writes."""
from common import *
import time,urllib.request as net,urllib.error as err,socket,tempfile
from http.client import HTTPException
from urllib.parse import urlparse
from concurrent.futures import ThreadPoolExecutor
from threading import Event,Lock
from discovery import ir_url
M=1048576
class Below(Exception):pass
class Invalid(Exception):pass
def routes(e):
    if external(e):
        r=product(e)
        if r.get('local_only'):return []
        urls=[r['url'],*r.get('alternates',[])]
        if r['name']=='ZTF 792 mirror':urls.append(ir_url(r['obs']))
        return list(dict.fromkeys(urls))
    if ztf(e):
        from check_ztf import BASE
        return [BASE+e.split('_')[3][1]+'_band/'+e+'.fits',ir_url(e)]
    return [f'https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/CFHT/{e}p.fits.fz']
def host(url):return urlparse(url).hostname
def request(url,lo,hi):
    if host(url) not in ('dataportal.eso.org','data.sdss.org','api.skymapper.nci.org.au','casdc.china-vo.org','irsa.ipac.caltech.edu','ps1images.stsci.edu','datalab.noirlab.edu',
                          'ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca'):raise Invalid('Unknown archive host')
    try:
        return net.urlopen(net.Request(url,headers={'Range':f'bytes={lo}-{hi}','Accept-Encoding':'identity'}),timeout=38 if host(url) in ('dataportal.eso.org','data.sdss.org') else 12)
    except err.HTTPError as exc:
        if exc.code in (403,404,410,416):raise Invalid(f'HTTP {exc.code}') from exc
        raise ConnectionError(f'HTTP {exc.code}') from exc
    except (err.URLError,OSError,HTTPException) as exc:raise ConnectionError('Archive connection interrupted') from exc

def _read(read,amount):
    # Only the network read is retriable. Keep writes and disk guards outside.
    try:return read(amount)
    except (socket.timeout,TimeoutError) as exc:raise ConnectionError('Archive read timed out') from exc
    except (OSError,HTTPException) as exc:raise ConnectionError('Archive read interrupted') from exc

def size_of(r,lo,hi):
    if r.status==206:
        m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''))
        if not m:raise Invalid('Missing Content-Range')
        a,b,total=map(int,m.groups())
        if a!=lo or b!=min(hi,total-1) or b<a or total>650000000:raise Invalid('Incorrect Content-Range')
        return total
    if r.status!=200 or lo:raise Invalid('Unsupported byte range')
    return int(r.headers.get('Content-Length') or 0)

def fits_header(data):
    # Bzip2 cannot yield the FITS header until a full block is available.
    # During probing recognise only the stream signature. Validate after decoding.
    if data.startswith(b'BZh') and data[3:4] in b'123456789' and data[4:10]==b'1AY&SY':return True
    if data.startswith(b'\x1f\x8b'):
        import zlib
        try:data=zlib.decompressobj(31).decompress(data,10)
        except zlib.error:return False
    return data.startswith(b'SIMPLE  =')

def unpack(part,guard):
    with part.open('rb') as f:
        magic=f.read(2)
        if magic not in (b'\x1f\x8b',b'BZ'):return
    import gzip,bz2
    codec=bz2 if magic==b'BZ' else gzip
    tmp=part.with_suffix('.unpacked')
    try:
        with codec.open(part,'rb') as src,tmp.open('wb') as dst:
            while True:
                guard()
                block=src.read(M)
                if not block:break
                if dst.tell()+len(block)>650000000:raise Invalid('Decompressed size exceeds limit')
                dst.write(block)
        tmp.replace(part)
    finally:tmp.unlink(missing_ok=True)

def sample(url,n,check,unit=M):
    # Dynamic cutouts ignore Range. Never read an unbounded body while probing.
    cancel=Event()
    def part(i):
        lo=i*unit;hi=lo+unit-1
        if cancel.is_set():return
        with request(url,lo,hi) as r:
            if i and r.status==200:return
            total=size_of(r,lo,hi)
            start=time.monotonic()
            data=bytearray()
            while len(data)<unit and not cancel.is_set():
                check()
                piece=_read(r.read1,min(65536,unit-len(data)))
                if not piece:break
                data.extend(piece)
                if time.monotonic()-start>12:raise Below('Speed sample timed out')
            if not i and not fits_header(data):raise Invalid('Archive did not return FITS')
            if len(data)<min(total-lo,unit) or not data:raise ConnectionError('Incomplete speed sample')
            return start,len(data),total,r.status
    try:
        with ThreadPoolExecutor(n) as pool:
            out=list(pool.map(part,range(n)))
        if not out[0]:raise Invalid('No valid sample')
        ranged=out[0][3]==206
        if not ranged:out=out[:1]
        if any(not v or v[2]!=out[0][2] for v in out):raise Invalid('Inconsistent range length')
        speed=sum(v[1] for v in out)/max(.001,time.monotonic()-min(v[0] for v in out))
        return dict(url=url,streams=n if ranged else 1,total=out[0][2],ranged=ranged,speed=speed)
    finally:cancel.set()

def select(e,minimum,check,report,health=None):
    unit=min(M,max(65536,int(minimum*M*3)))
    best=None
    failures=[]
    urls=routes(e)
    if health and health.bench:urls.sort(key=lambda u:-health.speed(e,host(u)))
    for url in urls:
        if health and not health.eligible(e,host(url),minimum):continue
        before=len(failures)
        measured=False
        if not minimum:
            check()
            report(host(url),1)
            try:
                with request(url,0,2879) as r:
                    total=size_of(r,0,2879)
                    start=time.monotonic()
                    if not fits_header(_read(r.read,2880)):raise Invalid('No FITS header')
                    return dict(url=url,streams=2 if r.status==206 and total>4*M else 1,total=total,
                                ranged=r.status==206,speed=2880/max(.001,time.monotonic()-start))
            except (ConnectionError,Invalid) as exc:
                failures.append(exc)
                continue
        is_range=host(url) in ('casdc.china-vo.org','ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca')
        for n in ((2,4) if is_range else (1,)):
            check()
            report(host(url),n)
            try:plan=sample(url,n,check,unit)
            except (ConnectionError,Invalid,Below) as exc:
                failures.append(exc)
                if n==2 and isinstance(exc,Invalid):
                    try:plan=sample(url,1,check,unit)
                    except (ConnectionError,Invalid,Below) as sub:failures.append(sub);break
                else:break
            measured=True
            if best is None or plan['speed']>best['speed']:best=plan
            if plan['speed']>=minimum*M:return plan
            if not plan['ranged'] or plan['speed']<minimum*M*.32:break
        if health:
            problems=failures[before:]
            if measured:health.failed(host(url),e,minimum,'slow')
            elif any(isinstance(x,(OSError,Below)) for x in problems):
                health.failed(host(url),e,minimum,'offline')
    if best is not None:raise Below(f"Best {best['streams']} streams combined {best['speed']/1024:.0f} KiB/s, below {minimum:g} MiB/s")
    if any(isinstance(x,Below) for x in failures):raise Below('Speed sample timed out')
    if failures and all(isinstance(x,Invalid) for x in failures):raise failures[-1]
    raise ConnectionError('Archive temporarily unreachable')

def transfer(plan,part,minimum,check,report,window=20):
    url,total=plan['url'],plan['total']
    resume=part.with_suffix('.resume.json')
    old=part.stat().st_size if part.exists() else 0
    identity=dict(url=url,total=total)
    same=load(resume,{})==identity
    if same and old and old==total:return
    start=old if same and plan['ranged'] and old<total else 0
    if old and not start:
        # A mirror change or a non-range restart must not truncate the old prefix
        # or relabel its sidecar if the replacement transfer fails.
        with tempfile.NamedTemporaryFile(dir=part.parent,prefix=part.name+'.',delete=False) as tmp:
            staging=Path(tmp.name)
        try:
            _stream(plan,staging,0,minimum,check,report,window)
            resume.unlink(missing_ok=True)
            staging.replace(part)
            save(resume,identity)
        finally:staging.unlink(missing_ok=True)
    else:
        if not same:save(resume,identity)
        _stream(plan,part,start,minimum,check,report,window)

def _stream(plan,part,start,minimum,check,report,window):
    url,n,total=plan['url'],plan['streams'],plan['total']
    lock=Lock()
    abort=Event()
    failures=[]
    since=None
    count=allbytes=0
    def meter(amount):
        nonlocal since,count,allbytes
        check()
        with lock:
            if abort.is_set():raise ConnectionError('Transfer canceled')
            tick=time.monotonic()
            if since is None:since=tick
            allbytes+=amount
            count+=amount
            if allbytes+start>650000000:raise Invalid('File exceeds size limit')
            dt=tick-since
            if dt>=window:
                speed=count/dt
                report(speed)
                if minimum and speed<minimum*M:
                    raise Below(f'Last {window} s {n} streams combined {speed/1024:.0f} KiB/s, below {minimum:g} MiB/s')
                since=tick;count=0
    def piece(bounds):
        lo,hi=bounds
        try:
            with request(url,lo,hi) as r:
                if r.status!=206 or size_of(r,lo,hi)!=total:raise Invalid('Range differs from speed sample')
                b=bytearray()
                while len(b)<hi-lo+1:
                    partdata=_read(r.read1,min(131072,hi-lo+1-len(b)))
                    if not partdata:raise ConnectionError('Range ended early')
                    meter(len(partdata))
                    b.extend(partdata)
                return b
        except Exception as exc:
            # Preserve the triggering failure even if an earlier range notices
            # cancellation first, or a sibling times out during shutdown.
            with lock:
                if not abort.is_set():failures.append(exc)
                abort.set()
            raise
    if plan['ranged']:
        block=2*M
        with part.open('ab' if start else 'wb') as f,ThreadPoolExecutor(n) as pool:
            try:
                for lo in range(start,total,n*block):
                    check()
                    ranges=[(p,min(total-1,p+block-1)) for p in range(lo,min(total,lo+n*block),block)]
                    tasks=[pool.submit(piece,b) for b in ranges]
                    for task in tasks:
                        try:data=task.result()
                        except Exception as exc:
                            if failures and exc is not failures[0]:raise failures[0] from None
                            raise
                        f.write(data);f.flush()
            finally:abort.set()
    else:
        with request(url,0,649999999) as r:
            if r.status!=200:raise Invalid('Response format changed')
            with part.open('wb') as f:
                while True:
                    b=_read(r.read1,131072)
                    if not b:break
                    meter(len(b));f.write(b)
    size=part.stat().st_size
    if not size or (total and size!=total):raise ConnectionError('File length mismatch')
