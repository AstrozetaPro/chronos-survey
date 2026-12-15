"""Recover one synthetic moving source among stationary objects without using any archive."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np

with tempfile.TemporaryDirectory(dir='work/chronos-m') as tmp:
    dest=Path(tmp).resolve()/'outputs/Chronos-M'
    dest.mkdir(parents=True)
    for p in Path('outputs/Chronos-M').glob('*.py'):
        shutil.copy(p,dest)
    shutil.copy('outputs/Chronos-M/link.cpp',dest)
    sys.path.insert(0,str(dest))
    import tracks, common
    ids=[f'ztf_sim{i}' for i in range(8)]
    for i,exp in enumerate(ids):
        sources=np.array([[4*i,2*i,15,200+4*i,100+2*i],
                          [55,60,20,410,420],[-15,-15,18,340,350]],dtype='f4')
        np.savez(common.source_file(exp,0),sources=sources,mjd=60000+i/240,
                 rms=.12,gaia=0,masked=0)
    sky=common.WORK/'synthetic.bin'
    hits=common.WORK/'hits'
    frames,times,hours,ref,_=tracks.pack(ids,sky,None)
    subprocess.run([tracks.compile_engine(),sky,hits],check=True,stdout=subprocess.PIPE)
    candidates=tracks.vet(hits,frames,times,hours,ref,ids)
    assert len(candidates)==1 and candidates[0]['hits']==8
    tr=candidates[0]
    assert np.allclose([tr['east'],tr['north']],[40,20],atol=.001)
    assert tr['rms_as']<.001
print('PASS synthetic 8-frame track recovered, stationary sources rejected')
