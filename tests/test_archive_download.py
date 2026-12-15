"""Exercise catalog parsing, speed checks, HTTP transport, FITS validation and storage offline."""
import io
from pathlib import Path
import shutil
import sys
import tempfile
from unittest.mock import patch
import numpy as np
from astropy.io import fits


class Reply(io.BytesIO):
    def __init__(self, data, request, ranged):
        self.status = 206 if ranged else 200
        self.headers = {}
        if ranged:
            bounds = request.get_header('Range').split('=')[1]
            lo, hi = map(int, bounds.split('-'))
            hi = min(hi, len(data) - 1)
            self.headers['Content-Range'] = f'bytes {lo}-{hi}/{len(data)}'
            data = data[lo:hi+1]
        self.headers['Content-Length'] = str(len(data))
        super().__init__(data)


with tempfile.TemporaryDirectory(dir='work/chronos-m') as tmp:
    dest = Path(tmp).resolve()/'outputs/Chronos-M'
    dest.mkdir(parents=True)
    for f in Path('outputs/Chronos-M').glob('*.py'):
        shutil.copy(f, dest)
    sys.path.insert(0, str(dest))
    import common as c
    import discovery as d
    import engine
    import transport

    db = c.archive()
    for provider, text in [
        ('ps', 'header\n0 0 0 0 i 60000 warp /rings.v3.skycell/mock.fits mock.wrp.visit 0'),
        ('ptf', 'expid,pfilename,infobits,obsmjd,filter\n12,proc/example/path/PTF_test.fits,0,60000,r'),
        ('ir', 'infobits,filefracday,field,ccdid,qid,filtercode,exptime,ra,dec,obsjd,seeing,maglimit\n'
               '0,20230225000000,101,3,2,zr,30,150,2,2460000.5,2,20'),
    ]:
        task = (provider, 150., 2.)
        rows = d.parse(task, text.encode())
        assert len(rows) == 1, provider
        d.merge(db, task, rows)
    c.save(c.ARCHIVE, db)
    responses = {}
    for e, r in db['rows'].items():
        frame = fits.PrimaryHDU(np.ones((128,128), dtype='f4'))
        frame.header.update({'FILTER': r['band'], 'MJD-OBS': r['t']-r['sec']/172800,
                             'EXPTIME': r['sec'], 'QID': 2, 'FILENAME': r['obs'].split('_q')[0]+'.fits'})
        buf = io.BytesIO()
        frame.writeto(buf)
        responses[r['url']] = buf.getvalue()

    def serve(request, timeout):
        return Reply(responses[request.full_url], request, 'irsa' in request.full_url)

    # Replace the HTTP boundary only. Run the normal speed gate and disk checks.
    with patch.object(transport.net, 'urlopen', side_effect=serve) as requests, patch.object(engine,'RESERVE',0):
        for e, r in db['rows'].items():
            engine.download('60000-'+r['band']+'-'+r['field'],[e])
            assert c.path_for(e).read_bytes() == responses[r['url']]
        assert requests.call_count >= 2*len(responses)
        count = requests.call_count
        engine.download('cached', list(db['rows']))
        assert requests.call_count == count
    assert not list(c.WORK.glob('*.part'))
print('PASS PS1, PTF and ZTF simulated HTTP downloads, validated FITS, cache reuse')
