"""Validated, calibrated single-epoch image products in field-local coordinates."""
from common import *
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from ztf import peaks
import eso_extra,wircam,twomass

def science_planes(hd,r,chip=0):
    # A SODA cutout can straddle detectors. Store disjoint pixel rows in one
    # virtual CCD, retaining the exact plane for subsequent postage stamps.
    if r.get('site') in ('W91','X11','309','809'):
        return [a for a in hd if eso_extra.science_plane(a)]
    return [hd[chip+1 if r['chips']>1 else 0]]

def image_header(hd,plane,r):
    if r.get('name')=='WIRCam':return wircam.header(hd,plane)
    if r.get('site') not in ('W91','X11','309','809'):return plane.header
    h=plane.header.copy()
    for k in ('MJD-OBS','MJD-END','ARCFILE','FILTER','INSTRUME','NCOMBINE','EXPTIME'):
        if k in hd[0].header:h[k]=hd[0].header[k]
    return h

def native_plane(hd,e,chip,y):
    offset=0
    for plane in science_planes(hd,product(e),chip):
        if offset<=y<offset+plane.shape[0]:return plane,y-offset
        offset+=plane.shape[0]
    raise ValueError('Cutout coordinates outside active detectors')

def validate(hd,e):
    r=product(e)
    if r.get('name')=='WIRCam':return wircam.validate(hd,r)
    if r['chips']>1:
        if len(hd)!=37 or str(hd[1].header['EXPNUM'])!=r['obs']:raise ValueError('MegaCam ID mismatch')
        for i,h in enumerate(hd[1:]):
            if h.name.lower()!=f'ccd{i:02}' or h.shape!=(4644,2112):raise ValueError('MegaCam size mismatch')
        hd[-1].section[-1:,-1:]
        return
    if r['site'] in ('W91','X11','309','809'):
        planes=science_planes(hd,r)
        if not planes:raise ValueError('Cutout misses active detectors')
        for plane in planes:
            if max(plane.shape)>6400:raise ValueError('Incorrect cutout dimensions')
            epoch(image_header(hd,plane,r),r)
            plane.section[-1:,-1:]
        return
    h=hd[0]
    if not h.shape or len(h.shape)!=2 or min(h.shape)<48 or max(h.shape)>6400:raise ValueError('Invalid image dimensions')
    if r['name'].startswith('ZTF'):
        if h.header['FILENAME']!=r['obs'].split('_q')[0]+'.fits' or int(h.header['QID'])!=int(r['obs'].split('_q')[1][0]):
            raise ValueError('ZTF ID mismatch')
    if r['name']=='DECam' and h.header.get('PRODTYPE','image').lower()!='image':raise ValueError('Not a science image')
    epoch(h.header,r)
    h.section[-1:,-1:]

def epoch(h,r):
    if r.get('eso_instr'):return eso_extra.epoch(h,r)
    if r.get('name')=='WIRCam':return wircam.epoch(h,r)
    if r.get('name') in twomass.NAMES:return twomass.epoch(h,r)
    if r['site'] in ('W91','X11'):
        if str(h['ARCFILE']).split('.fits')[0]!=r['archive_id']:raise ValueError('ESO Original image ID mismatch')
        if h['INSTRUME']!=('VIRCAM' if r['site']=='W91' else 'OMEGACAM'):raise ValueError('ESO Camera mismatch')
        t=(float(h['MJD-OBS'])+float(h['MJD-END']))/2
        if not math.isfinite(t) or abs(t-r['t'])>1/86400:raise ValueError('ESO Time window mismatch')
        return t
    if r['site']=='645':
        from astropy.time import Time
        from astropy.utils import iers
        iers.conf.auto_download=False
        if int(h['RUN'])!=r['scan'] or int(h['CAMCOL'])!=r['camcol'] or h['FILTER']!=r['band']:raise ValueError('SDSS Scan ID mismatch')
        t=float(Time(float(h['TAI'])/86400,format='mjd',scale='tai').utc.mjd)
        if not math.isfinite(t) or abs(t+744*.0263/86400-r['t'])>1/86400:raise ValueError('SDSS TAI Epoch mismatch')
        return t+744*.0263/86400
    if r['site']=='568':
        from hsc_access import epoch as warp_epoch
        t,_=warp_epoch(h)
        if abs(t-r['t'])>1/86400:raise ValueError('HSC Time mismatch')
        return t
    if r['site']=='C51':
        if f"WISE:{h['SCAN']}:{int(h['FRNUM']):03}"!=r['obs'] or "w"+str(h['BAND'])!=r['band']:raise ValueError('WISE Frame number or band mismatch')
        t=float(h['MJD_OBS'])
        if not math.isfinite(t) or abs(t-r['t'])>1/86400:raise ValueError('WISE Epoch mismatch')
        return t
    if r['name'] in ('PTF','iPTF','SkyMapper DR4') and str(h['FILTER']).strip().lower()!=r['band']:raise ValueError('Band mismatch')
    start=float(h.get('MJD-OBS',h.get('OBSMJD',float('nan'))))
    if str(h.get('TIMESYS','UTC')).upper()=='TAI' and math.isfinite(start):
        from astropy.time import Time
        start=Time(start,format='mjd',scale='tai').utc.mjd
    t=start+float(h['EXPTIME'])/172800
    if not math.isfinite(t) or abs(t-r['t'])>.003:raise ValueError('Exposure time differs from archive')
    return t

def celestial(h):
    if h.get('CTYPE1')!='RA---TNX':return WCS(h).celestial
    # Legacy IRAF TNX, full polynomial surfaces only. Reject unknown basis layouts.
    surfaces=[]
    for axis in (1,2):
        raw=''.join(str(h[k]).ljust(68) for k in sorted(h) if k.startswith(f'WAT{axis}_'))
        values=np.fromstring(raw.split('"')[1],sep=' ')
        if len(values)!=24 or tuple(values[:4])!=(3,4,4,1):raise ValueError('Unsupported TNX distortion coefficients')
        surfaces.append(values[8:].reshape(4,4))
    base=h.copy()
    for k in list(base):
        if k.startswith('WAT'):del base[k]
    base['CTYPE1']='RA---TAN';base['CTYPE2']='DEC--TAN'
    w=WCS(base).celestial
    class Corrected:
        has_celestial=True
        pixel_scale_matrix=w.pixel_scale_matrix
        def all_pix2world(self,xy,origin):
            cd=w.pixel_scale_matrix
            tangent=(xy+1-origin-w.wcs.crpix)@cd.T
            x,y=tangent.T
            offsets=np.column_stack([np.polynomial.polynomial.polyval2d(x,y,c.T) for c in surfaces])
            return w.all_pix2world(xy+offsets@np.linalg.inv(cd).T,origin)
    return Corrected()

def extract(e,chip):
    dst=source_file(e,chip)
    if dst.exists():return
    r=product(e)
    with fits.open(path_for(e)) as hd:
        offset=masked=0
        parts=[]
        refs=[]
        for hdu in science_planes(hd,r,chip):
            h=image_header(hd,hdu,r)
            w=celestial(h)
            if not w.has_celestial:raise ValueError('Missing celestial coordinates')
            pixel=3600*np.mean(np.linalg.norm(w.pixel_scale_matrix,axis=0))
            if not .1<pixel<(3.1 if r['site']=='C51' else 1.5):raise ValueError('Pixel scale mismatch')
            t=epoch(h,r)
            image=hdu.data.astype('f4')
            if r['chips']==36:
                from detect import extract as cfht_peaks
                a,nmask=cfht_peaks(image)
                xy,snr=a[:,:2],a[:,2]
            else:
                seeing=float(h.get('FWHM',0) or 0)
                if not 1.3<seeing<8:seeing=2.4 if r['site']=='I41' else max(1.8,min(5.,1.1/pixel))
                xy,snr,nmask=peaks(image,seeing)
            center,scale=frame(e)
            pos=w.all_pix2world(xy,0)
            sky=((pos-center+180)%360-180)*scale
            good=np.isfinite(sky).all(1)&(np.abs(sky).max(1)<2399)
            masked+=nmask
            xy=xy.copy()
            xy[:,1]+=offset
            offset+=image.shape[0]
            if good.sum() and good.sum()>=.75*len(pos):parts.append(np.c_[sky[good],snr[good],xy[good]])
            ref=float(np.hypot(h.get('ASTRRMS1',0.),h.get('ASTRRMS2',0.))*3600)
            if not math.isfinite(ref) or ref>.6:raise ValueError('Astrometric residual too large')
            refs.append(ref)
        if not parts or sum(map(len,parts))<3:raise ValueError('Too few valid sources or wrong field')
        ref=max(refs)
        # -1 denotes an unreported external WCS uncertainty, never a measured zero.
        tmp=dst.with_suffix('.part')
        with tmp.open('wb') as f:
            np.savez(f,sources=np.vstack(parts).astype('f4'),mjd=t,
                observer=[float(h['SUN2SC'+a]) for a in 'XYZ'] if r['site']=='C51' else [],gaia=0,reference_count=h.get('ASTROMN',0),rms=ref or -1,masked=masked,infobits=h.get('INFOBITS',0))
        tmp.replace(dst)
        return int(good.sum())
