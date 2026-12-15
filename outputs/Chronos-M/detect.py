"""Detect in native CCD pixels, register to Gaia, persist a compact per-chip catalogue."""
import os
import sys
import warnings
import re
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from common import DATA,WORK,source_file,path_for,CENTER,SCALE
from scan import mapping
from registration import basis, local_fit, relative_fit
warnings.filterwarnings("ignore",category=FITSFixedWarning)
def reference(w,shape,mjd):
    GAIA=np.genfromtxt(DATA/'gaia.csv',delimiter=',',skip_header=1)
    sky=GAIA[:,:2].copy()
    years=(mjd-57388.5)/365.25
    sky+=years*np.nan_to_num(GAIA[:,3:5])/3.6e6/np.c_[np.cos(np.radians(sky[:,1])),np.ones(len(sky))]
    ref=w.all_world2pix(sky,0)
    return ref[((ref>-250)&(ref<np.array(shape[::-1])+250)).all(1)]

def plate(peaks,ref):
    # Prioritize the high signal peaks to avoid spuriously fitting the noise field.
    for size in [500,2000,len(peaks)]:
        try:
            _,matrix,n,res=mapping(peaks[:size,:2],ref,450)
            if n>=8 and res*.187<=.25:
                return matrix,int(n),float(res*.187)
        except ValueError:
            pass
    raise ValueError(f"Gaia registration failed ({len(ref)} stars, {len(peaks)} peaks)")

def extract(im):
    invalid=(im<=0)|~np.isfinite(im)
    # Weighted smoothing near blank columns prevents the false edge peaks found in K.
    valid=(~invalid).astype('f4')
    im[invalid]=0
    def smooth(sigma):
        weight=gaussian_filter(valid,sigma)
        return gaussian_filter(im,sigma)/np.maximum(.02,weight)
    b=smooth(1.8)-smooth(6.)
    b[invalid]=0
    sample=b[::4,::4]
    med=np.median(sample)
    noise=1.4826*np.median(np.abs(sample-med))
    if not noise>0:raise ValueError("no usable background")
    b-=med
    b/=noise
    y,x=np.nonzero((b>4)&(b<180)&(maximum_filter(b,9)==b))
    ok=(x>=6)&(x<im.shape[1]-6)&(y>=6)&(y<im.shape[0]-6)
    y,x=y[ok],x[ok]
    yy,xx=np.mgrid[-5:6,-5:6]
    q=im[y[:,None,None]+yy,x[:,None,None]+xx]
    bad=q<=0
    q[bad]=np.nan
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        q-=np.nanmedian(q[:,np.hypot(xx,yy)>4],axis=1)[:,None,None]
    q=np.nan_to_num(q)
    wt=np.maximum(q,0)*np.exp(-(xx*xx+yy*yy)/14)
    total=np.maximum(1,wt.sum((1,2)))
    ratio=q.max((1,2))/total
    keep=(ratio>.018)&(ratio<.29)&(bad.sum((1,2))<=12)
    xcen=x+(wt*xx).sum((1,2))/total
    ycen=y+(wt*yy).sum((1,2))/total
    peaks=np.c_[xcen,ycen,b[y,x]][keep]
    return peaks[np.argsort(-peaks[:,2])],int(invalid.sum())

def detect(exp,chip):
    dst=source_file(exp,chip)
    if dst.exists():
        with np.load(dst) as z:
            return len(z['sources'])
    with fits.open(path_for(exp),lazy_load_hdus=True) as hd:
        h=hd[chip+1]
        if h.name.lower()!=f'ccd{chip:02}' or int(h.header['EXPNUM'])!=exp:
            raise ValueError("unexpected CCD or exposure")
        mjd=h.header['MJD-OBS']+h.header['EXPTIME']/172800.
        w=WCS(h.header)
        x0,x1,y0,y1=map(int,re.findall(r'\d+',h.header['DATASEC']))
        x0-=1
        y0-=1
        peaks,bad=extract(h.data[y0:y1,x0:x1].astype('f4'))
        peaks[:,:2]+=[x0,y0]
        ref=reference(w,h.shape,mjd)
        parent=0
        try:
            matrix,n,rms=plate(peaks,ref)
            pixels=np.c_[peaks[:,:2],np.ones(len(peaks))]@matrix
        except ValueError:
            try:
                matrix,n,rms=local_fit(h.data,ref)
            except ValueError:
                matrix,n,rms,parent=relative_fit(exp,chip,w,peaks)
            pixels=peaks[:,:2]+basis(peaks[:,:2])@matrix
        sky=(w.all_pix2world(pixels,0)-CENTER)*SCALE
        sources=np.c_[sky,peaks[:,2],peaks[:,:2]].astype('f4')
        if not np.isfinite(sources).all():raise ValueError("invalid astrometry")
        tmp=dst.with_suffix('.part')
        with tmp.open('wb') as handle:
            np.savez(handle,sources=sources,mjd=mjd,gaia=(0 if parent else n),reference_count=n,parent=parent,rms=rms,matrix=matrix,masked=bad,shape=[y1-y0,x1-x0])
        tmp.replace(dst)
        return len(peaks)
