from pathlib import Path
import sys,tempfile,shutil
import numpy as np
from astropy.io import fits
base=Path.cwd()
with tempfile.TemporaryDirectory(dir=base/'work/chronos-m') as temp:
    dest=Path(temp)/'outputs/Chronos-M'
    dest.mkdir(parents=True)
    for f in (base/'outputs/Chronos-M').glob('*.py'):shutil.copy(f,dest)
    sys.path.insert(0,str(dest))
    import inventory as inv,storage as st,common as c,engine as en,priority as p
    key='55555-r-ztf';ids=['ztf_test'+str(i) for i in range(4)]
    c.save(p.INDEX,{'groups':{key:{'kind':'recovery'}},'extra':{}})
    assert en.threshold(key)==.0625 and en.threshold('other')==1
    c.save(c.HELD,{key:dict(speed='Measured 271 KiB/s, below 0.5 MiB/s',minimum=.5),'s':dict(speed='Last 20 s 31 KiB/s',minimum=.5),'t':dict(speed='Timeout',minimum=.5)})
    assert en.migrate(64)==[key] and set(c.load(c.HELD))=={'s','t'}
    arr=np.arange(150*150).reshape(150,150).astype('f4')
    for i,e in enumerate(ids):
        a=c.path_for(e)
        fits.writeto(a,arr+i)
        if i!=3:st.acquired(key,e,a,'protected' if i==2 else '')
        np.savez(c.source_file(e,0),sources=np.array([[0,0,6,70,80]]),mjd=55555.)
    obs=dict(exposure=ids[0],ccd=0,x=70.,y=80.)
    rec=dict(batch=key,ids=ids,tracks=[dict(status='review',observations=[obs])],finished=c.now())
    c.save(c.RESULT/(key+'.json'),rec)
    c.save(c.RESULT/(key+'.summary.json'),dict(ids=ids))
    c.save(c.ROOT/'dashboard.json',dict(batches=[dict(key=key,ids=ids)]))
    def finish():return st.finalize(key,ids,lambda:None,lambda x:None)
    original=c.source_file(ids[1],0)
    saved=original.read_bytes()
    original.write_bytes(b'broken')
    try:finish()
    except ValueError:pass
    else:raise AssertionError('bad cache')
    assert all(c.path_for(e).exists() for e in ids)
    original.write_bytes(saved)
    freed,kept=finish()
    assert freed>0 and kept==1
    assert [c.path_for(e).exists() for e in ids]==[False,False,True,True]
    assert np.array_equal(fits.getdata(next((dest/'cutouts'/key).glob('*.fits'))),arr[32:129,22:119])
    assert st.release(key)==(0,0)
    print('PASS: verified cutouts, corrupt cache rollback, ownership, retention, speed migration and repeat cleanup')
