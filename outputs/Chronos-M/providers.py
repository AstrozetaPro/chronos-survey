"""Single-exposure cutouts, with physical frame IDs independent of sky tile."""
import csv,io,re,math,warnings
from urllib.parse import urlencode
SM='https://api.skymapper.nci.org.au/public/siap/dr4/'
IR='https://irsa.ipac.caltech.edu/ibe/'
PATH={'ptf':'ptf/images/level1','wise':'wise/merge/merge_p1bm_frm'}
NAMES=('SkyMapper DR4','PTF','iPTF','WISE','NEOWISE-R')
def endpoint(f,x,y):
    if f=='sm':return SM+'query?'+urlencode(dict(POS=f'{x},{y}',SIZE=.09,FORMAT='image/fits',VERB=3))
    return IR+'search/'+PATH[f]+'?'+urlencode(dict(POS=f'{x},{y}',SIZE=.01,ct='csv'))

def parse(f,x,y,b,add):
    if f=='sm':
        from astropy.table import Table
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            rows=Table.read(io.BytesIO(b),format='votable')
    else:
        rows=csv.DictReader(io.StringIO(b.decode()))
        if ('expid' if f=='ptf' else 'scan_id') not in (rows.fieldnames or []):raise ValueError('Expected an IRSA exposure table')
    for r in rows:
        try:
            if f=='sm':
                url=str(r['get_fits'])
                obs=str(r['unique_image_id'])
                if not url.startswith(SM+'get_image?') or not re.fullmatch(r'\d{14}-\d+',obs):continue
                sec=float(r['exptime'])
                add(NAMES[0],'Q55',[x,y],'SM:'+obs[:14],float(r['mjd_obs'])+sec/172800,sec,r['band'],url,
                    min(.045,min(map(float,r['size']))/7200),float(r['filesize'])/1000,quality=float(min(r['size'])))
            elif f=='ptf':
                path=r['pfilename']
                if not re.fullmatch(r'proc/[\w/]+/PTF_[\w]+\.fits',path) or int(r['infobits']):continue
                url=IR+'data/'+PATH[f]+'/'+path+f'?center={x},{y}&size=512pix'
                t=float(r['obsmjd'])
                # IBE does not supply exposure duration. Use only for footprint planning.
                add('PTF' if t<56293 else 'iPTF','I41',[x,y],'PTF:'+str(int(r['expid'])),t+30/86400,60.,
                    r['filter'],url,.071,1.1,nominal=True)
            else:
                band=int(r['band'])
                if band not in (1,2) or min(int(r['qual_frame']),int(r['qual_scan']))<=0:continue
                scan=r['scan_id'];n=f"{int(r['frame_num']):03}"
                if not re.fullmatch(r'\d{5}[a-z]',scan) or r['scangrp']!=scan[-2:]:continue
                name='NEOWISE-R' if int(r['image_set'])>=6 else 'WISE'
                url=IR+'data/'+PATH[f]+f'/{scan[-2:]}/{scan}/{n}/{scan}{n}-w{band}-int-1b.fits?center={x},{y}&size=240pix'
                # Separate filters, same physical observation for orbital evidence.
                add(name,'C51',[x,y],f'WISE:{scan}:{n}',float(r['mjd_obs']),float(r['exptime']),f'w{band}',url,
                    .091,.25,tile=(x,y,band))
        except (TypeError,ValueError,OverflowError):continue
