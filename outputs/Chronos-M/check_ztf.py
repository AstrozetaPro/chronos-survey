"""Small mainland mirror check. No exposures or partial FITS files are kept."""
import json
import re
import time
from collections import defaultdict
from pathlib import Path
from urllib.request import Request, urlopen

BASE = ('https://casdc.china-vo.org/mirror/ZTF-images-field-792/'
        'ZTF_data/field-000792_ccdid-01_qid-1/')
TEMP = Path(__file__).resolve().parents[2] / 'work' / 'chronos-m'
SIZE = 1024**2


def inventory():
    nights = defaultdict(list)
    for band in ('g', 'r'):
        folder = BASE + band + '_band/'
        with urlopen(folder, timeout=12) as response:
            page = response.read().decode()
        ids = sorted(set(re.findall(r'ztf_(\d{14})_000792_z'+band+r'_c01_o_q1_sciimg\.fits',page)))
        for ident in ids:
            name = f'ztf_{ident}_000792_z{band}_c01_o_q1_sciimg.fits'
            nights[ident[:8]+'-'+band].append((int(ident[8:]), folder+name))
    groups = []
    for key,items in nights.items():
        minutes = (items[-1][0] - items[0][0])*1440/1e6
        if len(items)>=6 and minutes>=27:
            groups.append(dict(utc_band=key,minutes=round(minutes,2),count=len(items),
                               urls=[url for _,url in items]))
    return sorted(groups,key=lambda g: -g['count'])


def measure(url):
    with urlopen(Request(url,headers={'Range':f'bytes=0-{SIZE-1}'}),timeout=12) as r:
        if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes 0-{SIZE-1}/'):
            raise ValueError('服务器没有返回指定分段')
        first=r.read(1)
        start=time.monotonic()
        body=first+r.read(SIZE-1)
        elapsed=time.monotonic()-start
        if len(body)!=SIZE or not body.startswith(b'SIMPLE  ='):
            raise ValueError('FITS 样本不完整')
        return round(1/elapsed,3)


if __name__=='__main__':
    groups=inventory()
    if not groups:
        raise SystemExit('未找到符合时间条件的同波段组')
    print('ZTF 792 / CCD01 Q1，同一 UTC 日及滤镜，至少 6 幅、跨度至少 27 分钟')
    print(len(groups),'组，合计',sum(g['count'] for g in groups),'幅。只核对目录，不代表已经盲搜。')
    TEMP.mkdir(parents=True,exist_ok=True)
    out=TEMP/'ztf792-c01-q1.json'
    out.write_text(json.dumps(groups,indent=2))
    best=groups[0]
    print(best['utc_band'],best['count'],'幅，跨度',best['minutes'],'分钟')
    print('国内镜像 1 MiB 样本',measure(best['urls'][0]),'MiB/s')
