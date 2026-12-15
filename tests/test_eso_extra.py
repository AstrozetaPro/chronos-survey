"""Offline ESO TAP/header samples and synthetic quality controls, no downloads."""
from pathlib import Path
import sys
from urllib.parse import parse_qs,urlsplit
import numpy as np
from astropy.io import fits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'outputs/Chronos-M'))
import eso_extra as ex
sample=[
'VIMOS,VIMOS,pawprint,ADP.2018-03-22T10:46:45.550,146.854528,7.762674,52730.01246674,52730.02587804,1049.913,1158.73632,12,0.2059,V,23.89',
'HAWKI,HAWKI,pawprint,ADP.2016-07-26T11:56:13.383,271.146194,-22.562725,54586.41322421,54586.41751957,195.0,371.119104,3,0.1065,J,',
'SOFI,PESSTO,,ADP.2014-09-16T11:49:45.823,62.96428,-5.90223,56296.1322057,56296.1457933,1080.0,1173.96864,12,0.288,J,20.753']
def rows(values):
    out=[]
    ex.parse('esox',146.85,7.76,('\n'.join([ex.COLUMNS]+values)+'\n').encode(),lambda *a,**kw:out.append((a,kw)))
    return out
accepted=rows(sample+sample+[sample[1].replace('pawprint',''),sample[2].replace('PESSTO','OTHER'),sample[0].replace('1158.73632','18')])
assert len(accepted)==3
for i,(args,r) in enumerate(accepted):
    assert args[0]==ex.NAMES[i] and args[1] in ('309','809')
    assert r['combined']>1 and r['span']<=1500
    assert urlsplit(args[7]).hostname=='dataportal.eso.org'
    assert parse_qs(urlsplit(args[7]).query)['ID']==[r['archive_id']]
    r.update(t=args[4])
    h={'MJD-OBS':float(sample[i].split(',')[6]),'MJD-END':float(sample[i].split(',')[7]),'NCOMBINE':r['combined'],'ARCFILE':r['archive_id']+'.fits','INSTRUME':r['eso_instr']}
    assert ex.epoch(h,r)==args[4]
    for bad in ({'NCOMBINE':1},{'ARCFILE':'bad'},{'INSTRUME':'wrong'},{'MJD-END':h['MJD-END']+.0001},{'PRODCATG':'VARIANCE'}):
        try:ex.epoch({**h,**bad},r)
        except ValueError:pass
        else:raise AssertionError(bad)
for label,want in [('CHIP1.INT1',True),('CCD-59B',True),('VAR',False),('PIXEL_MASK',False),('CCD-59B.WEIGHT',False)]:
    hdu=fits.ImageHDU(np.zeros((64,64)),name=label)
    hdu.header.update(CTYPE1='RA---TAN',CTYPE2='DEC--TAN')
    assert ex.science_plane(hdu)==want
query=parse_qs(urlsplit(ex.endpoint('esox',5.,1.,53000,53001)).query)['QUERY'][0]
assert 't_max>=52999.0' in query and 't_min<=53002.0' in query
try:rows([sample[0]]*2001)
except ValueError:pass
else:raise AssertionError('unreported truncation')
print('PASS ESO optical/NIR TAP parsing, duplicate rejection, date query, SODA URL, header and plane gates')
