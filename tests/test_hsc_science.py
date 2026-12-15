"""Offline synthetic HSC calibration, grouping, recovery and replay regression."""
import tempfile,shutil,io,tarfile,sys
from pathlib import Path
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

def frame(visit,kind='HSC-WARP-IMAGE',filt='HSC-I2',seed=1,mask=False,clock=True):
    w=WCS(naxis=2)
    w.wcs.crpix=[32,32]
    w.wcs.crval=[150,2]
    w.wcs.cdelt=[-.168/3600,.168/3600]
    w.wcs.ctype=['RA---TAN','DEC--TAN']
    hdr=w.to_header()
    hdr['FILTER']=filt;hdr['VISIT']=visit;hdr['EXPTIME']=120.
    if clock:hdr['MJD-BEG']=58999.02+.005*(visit-100)
    raw=np.random.default_rng(seed).normal(size=(64,64)).astype('f4')
    layer=fits.CompImageHDU(raw,hdr,quantize_level=0.) if kind=='tile' else fits.ImageHDU(raw,hdr,name=kind)
    hdus=[fits.PrimaryHDU(),layer]
    if mask:hdus.extend(fits.ImageHDU(raw,hdr,name=n) for n in ('MSK','BADPIX','VAR','ERR','IMAGE_MASK','INVVAR','WEIGHT'))
    f=io.BytesIO();fits.HDUList(hdus).writeto(f,checksum=True)
    return f.getvalue()

def packet(members):
    f=io.BytesIO()
    with tarfile.open(fileobj=f,mode='w') as tf:
        for i,data in members:
            m=tarfile.TarInfo(f'arch-9-1/2-warps-HSC-I-9812-pdr3_dud/warp-{i}.fits')
            m.size=len(data);tf.addfile(m,io.BytesIO(data))
    f.seek(0)
    return f

with tempfile.TemporaryDirectory(dir=Path.cwd()/'work/chronos-m') as folder:
    root=Path(folder)/'outputs/Chronos-M';root.mkdir(parents=True)
    for p in Path('outputs/Chronos-M').glob('*.py'):shutil.copy(p,root)
    sys.path.insert(0,str(root))
    import hsc_access as h,common as c,discovery as d,priority,imaging
    assert h.BASE.parent.parent==root
    h.queue=lambda:{}
    priority.build=lambda *args:None
    good=[(i,frame(i,kind='tile' if i==100 else 'HSC-WARP-IMAGE',mask=True)) for i in range(100,106)]
    bad=[(110,frame(110,'VARIANCE')),(111,frame(111,filt='HSC-Z')),(112,frame(113)),(114,frame(114,clock=False))]
    broken=bytearray(frame(115));broken[-2890]^=1
    bad.append((115,bytes(broken)))
    result=h.ingest(packet(good+bad+[good[2]]),online=True)
    print(result)
    assert result['accepted']==6 and result['duplicates']==1 and result['rejected']==len(bad)
    assert len(c.archive()['jobs'])==1 and len(c.archive()['rows'])==6
    for e in c.archive()['rows']:
        with fits.open(c.path_for(e)) as hd:imaging.validate(hd,e)
    with tarfile.open(h.RETRY) as f:assert len(f.getmembers())==len(bad)
    stamps={p:p.stat().st_mtime_ns for p in h.BASE.glob('*')}
    result=h.ingest(packet(good+[(101,frame(101,seed=2))]))
    print(result)
    assert result['duplicates']==6 and result['accepted']==0 and result['rejected']==1
    assert stamps=={p:p.stat().st_mtime_ns for p in h.BASE.glob('*')}
    # A failed archive update cannot leak staged entries or indexed files.
    orig=c.ARCHIVE.read_bytes()
    with patch.object(d,'regroup',side_effect=RuntimeError('db unavailable')):
        try:h.ingest(packet([(120,frame(120))]),online=True)
        except RuntimeError:pass
        else:assert False
    assert orig==c.ARCHIVE.read_bytes() and len(c.archive()['rows'])==6
    assert stamps=={p:p.stat().st_mtime_ns for p in h.BASE.glob('*')}
    # Interrupt while reading the second member, after first completed.
    raw=packet([(130,frame(130)),(131,frame(131))]).getvalue()
    try:h.ingest(io.BytesIO(raw[:len(raw)//2+1024]),online=True)
    except tarfile.ReadError:pass
    else:assert False
    assert c.ARCHIVE.read_bytes()==orig
    with (c.WORK/'hsc-interrupted.tar').open('rb') as f:assert h.ingest(f)['accepted']==1
    print('PASS HSC scientific HDUs, integrity, metadata, de-duplication, rollback, offline recovery')
