"""A real DR17 Field row and adversarial variants, offline, no production writes."""
from pathlib import Path
import sys
from urllib.parse import urlparse,parse_qs
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'outputs'/'Chronos-M'))
import sdss_wide as sd
import imaging
header='run,rerun,camcol,field,quality,ra,dec,ramin,ramax,decmin,decmax,mjd_u,mjd_g,mjd_r,mjd_i,mjd_z,stripe'
sample='1462,301,4,164,3,149.931667789978,2.15239932915222,149.846916339321,150.016300521999,2.03773051765756,2.26694877730518,51669.20411724,51669.20577577,51669.20245871,51669.20328798,51669.20494651,11'
def row(**kw):
    r=dict(zip(header.split(','),sample.split(',')))
    return ','.join(str(kw.get(k,v)) for k,v in r.items())
def read(*lines):
    out=[]
    data=('#Table1\n'+header+'\n'+'\n'.join(lines)).encode()
    sd.parse('sdwide',150,2.2,data,lambda *a,**kw:out.append((a,kw)))
    return out
group=read(sample,sample)
assert len(group)==5 and {r[0][6] for r in group}==set('ugriz')
assert ''.join(r[0][6] for r in sorted(group,key=lambda r:r[0][4]))=='riuzg'
args,meta=group[2]
assert args[1]=='645' and args[3]=='frame-r-001462-4-0164' and meta['tile']=='1462:4:164'
assert args[7]=='https://data.sdss.org/sas/dr17/eboss/photoObj/frames/301/1462/4/frame-r-001462-4-0164.fits.bz2'
assert abs(args[4]-(51669.20245871+(744*.0263-32)/86400))<1e-8
hdr=dict(RUN=1462,CAMCOL=4,FILTER='r',TAI=51669.20245871*86400)
assert abs(imaging.epoch(hdr,dict(meta,site='645',band='r',t=args[4]))-args[4])<1e-8
assert not read(row(stripe=82),row(rerun=40),row(run=106000),row(quality=4),row(quality=5),row(quality=1),
                row(mjd_u='nan'),row(mjd_i=''),row(mjd_r=51669.20411724),row(dec=99),row(camcol=7))
wrapped=read(row(ra=359.99,ramin=359.903,ramax=.075))
assert len(wrapped)==5 and wrapped[0][0][10][1][0]<.1
q=parse_qs(urlparse(sd.endpoint('sdwide',.1,2.1,51667,51670)).query)['cmd'][0]
assert ' OR f.ra' in q and 'r.stripe<>82' in q and 'f.mjd_r BETWEEN' in q
for lines in ([sample,row(quality=2)],[sample]*(sd.LIMIT+1)):
    try:read(*lines)
    except ValueError:pass
    else:raise AssertionError('ambiguous or truncated metadata should never be committed')
print('PASS SDSS wide single-visit metadata, five-band chronology and epoch, footprint wrap, quality, coadd and Stripe exclusions')
