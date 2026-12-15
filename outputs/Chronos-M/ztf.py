"""ZTF Field 792 science images, CCD01 Q1. Use the calibrated TPV WCS."""
import numpy as np
from astropy.wcs import WCS
from astropy.io import fits
from scipy.ndimage import gaussian_filter,maximum_filter
from common import path_for,source_file,ZCENTER,ZSCALE

def validate(hd,exp):
    h=hd[0].header
    if (hd[0].shape!=(3080,3072) or h['FIELDID']!=792 or h['CCDID']!=1 or h['QID']!=1
        or h['FILENAME']!=exp.split('_q1_')[0]+'.fits' or h['BITPIX']!=-32
        or not np.isfinite(h['OBSMJD']) or not 0<h['EXPTIME']<3600):
        raise ValueError('ZTF Exposure, field or quadrant mismatch')
    hd[0].section[-1:,-1:]

def peaks(im,seeing):
    # Matched smoothing at the delivered image scale. Exclude masked borders.
    good=np.isfinite(im)
    sample=im[::5,::5]
    level=np.nanmedian(sample)
    im[~good]=level
    sigma=np.clip(seeing/2.355,.8,1.8)
    b=gaussian_filter(im,sigma)-gaussian_filter(im,5.)
    med=np.median(b[::4,::4])
    noise=1.4826*np.median(np.abs(b[::4,::4]-med))
    if not np.isfinite(noise) or noise<=0:raise ValueError('Invalid background noise')
    b=(b-med)/noise
    y,x=np.nonzero((b>4.5)&(b<250)&(b==maximum_filter(b,5)))
    use=(x>=5)&(y>=5)&(x<im.shape[1]-5)&(y<im.shape[0]-5)
    x,y=x[use],y[use]
    dy,dx=np.mgrid[-4:5,-4:5]
    yy,xx=y[:,None,None]+dy,x[:,None,None]+dx
    q=im[yy,xx]
    q-=np.median(q[:,dx*dx+dy*dy>=12],axis=1)[:,None,None]
    weights=np.maximum(q,0)*np.exp(-(dx*dx+dy*dy)/(6*sigma*sigma))
    # Flux units vary by archive (KiDS reports very small calibrated flux).
    total=np.maximum(weights.sum((1,2)),np.finfo('f4').tiny)
    ratio=q.max((1,2))/total
    keep=good[yy,xx].all((1,2))&(ratio<.65)&(ratio>.025)
    xy=np.c_[x+(weights*dx).sum((1,2))/total,y+(weights*dy).sum((1,2))/total]
    return xy[keep],b[y,x][keep],int((~good).sum())

def detect_ztf(exp,chip):
    dst=source_file(exp,chip)
    if dst.exists():return
    with fits.open(path_for(exp)) as hd:
        validate(hd,exp)
        h=hd[0].header
        w=WCS(h)
        mjd=float(h['OBSMJD'])+float(h['EXPTIME'])/172800.
        rms=3600*np.hypot(h['ASTRRMS1'],h['ASTRRMS2'])
        if not w.has_celestial or not 0<rms<.45:raise ValueError('ZTF Insufficient astrometric precision')
        xy,snr,masked=peaks(hd[0].data.astype('f4'),float(h['SEEING']))
        sky=(w.all_pix2world(xy,0)-ZCENTER)*ZSCALE
        if len(xy)<20 or not np.isfinite(sky).all() or np.abs(sky).max()>=2399:
            raise ValueError('ZTF Invalid source count or field coordinates')
        tmp=dst.with_suffix('.part')
        with tmp.open('wb') as f:
            np.savez(f,sources=np.c_[sky,snr,xy].astype('f4'),mjd=mjd,rms=rms,gaia=0,
                     reference_count=h.get('ASTROMN',0),masked=masked,infobits=h.get('INFOBITS',0))
        tmp.replace(dst)
        return len(xy)
