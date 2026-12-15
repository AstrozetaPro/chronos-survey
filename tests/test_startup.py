"""Start a pristine local dashboard on an ephemeral loopback port. No survey traffic."""
from pathlib import Path
import http.client
import json
import shutil
import sys
import tempfile
import threading

with tempfile.TemporaryDirectory(dir='work/chronos-m') as tmp:
    dest=Path(tmp).resolve()/'outputs/Chronos-M'
    shutil.copytree('outputs/Chronos-M',dest,
                    ignore=shutil.ignore_patterns('work','results','data','*.log','*.json','__pycache__'))
    shutil.copy('outputs/Chronos-M/seeds/ztf792-c01-q1.json',dest/'seeds')
    sys.path.insert(0,str(dest))
    import server, tracks
    server.initialize()
    assert tracks.compile_engine().is_file()
    with server.ThreadingHTTPServer(('127.0.0.1',0),server.Handler) as httpd:
        server.PORT=httpd.server_port
        thread=threading.Thread(target=httpd.serve_forever,daemon=True)
        thread.start()
        def read(url):
            client=http.client.HTTPConnection('127.0.0.1',server.PORT,timeout=10)
            client.request('GET',url)
            resp=client.getresponse()
            data=resp.read()
            client.close()
            assert resp.status==200
            return json.loads(data) if url.startswith('/api/') else data.decode()
        try:
            assert 'Search dashboard' in read('/')
            assert read('/api/summary')['batches']==[]
            status=read('/api/status')
            assert status['phase']=='idle' and not status['live']
            assert len(status['queue'])==15 and status['inventory']['products']==191
            assert not list((dest/'data').glob('*.fits*'))
        finally:
            httpd.shutdown()
            thread.join()
print('PASS clean startup, C++ build, idle dashboard, public exposure index')
