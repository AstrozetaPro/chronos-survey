"""Offline regression tests for partial HTTP reads, cancellation and resume."""
import io,sys,socket,tempfile,threading,unittest
from http.client import IncompleteRead
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'outputs/Chronos-M'))
import transport as t

BODY=b'SIMPLE  ='+b'1'*(2*t.M-9)+b'2'*(2*t.M)
class Response(io.BytesIO):
    def __init__(self,lo,hi,ranged=True):
        self.status=206 if ranged else 200
        chunk=BODY[lo:hi+1] if ranged else BODY
        self.headers={'Content-Range':f'bytes {lo}-{lo+len(chunk)-1}/{len(BODY)}','Content-Length':str(len(chunk))}
        super().__init__(chunk)

class Case(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        self.part=Path(tmp.name)/'test.full.part'
        self.resume=self.part.with_suffix('.resume.json')
        self.plan=dict(url='mock://archive',streams=1,total=len(BODY),ranged=True)
        p=patch.object(t,'request',side_effect=AssertionError('no real network'))
        self.request=p.start()
        self.addCleanup(p.stop)
    def download(self,guard=lambda:None):
        t.transfer(self.plan,self.part,0,guard,lambda speed:None)
    def test_timeout_then_resume(self):
        offsets=[]
        def read(url,lo,hi):
            offsets.append(lo)
            r=Response(lo,hi)
            if len(offsets)==2:r.read1=lambda n:(_ for _ in ()).throw(socket.timeout('mock'))
            return r
        self.request.side_effect=read
        with self.assertRaisesRegex(ConnectionError,'read timed out'):self.download()
        self.assertEqual(self.part.read_bytes(),BODY[:2*t.M])
        self.download()
        self.assertEqual(offsets,[0,2*t.M,2*t.M])
        self.assertEqual(self.part.read_bytes(),BODY)
    def test_mirror_restart_does_not_corrupt_prefix(self):
        prior=dict(url='mock://old',total=len(BODY))
        t.save(self.resume,prior)
        self.part.write_bytes(b'prior')
        for ranged in (False,True):
            self.plan['ranged']=ranged
            def read(url,lo,hi):
                r=Response(lo,hi,ranged)
                r.read1=lambda n:(_ for _ in ()).throw(IncompleteRead(b''))
                return r
            self.request.side_effect=read
            with self.assertRaisesRegex(ConnectionError,'read interrupted'):self.download()
            self.assertEqual(self.part.read_bytes(),b'prior')
            self.assertEqual(t.load(self.resume),prior)
            self.assertEqual(len(list(self.part.parent.iterdir())),2)
        self.request.side_effect=lambda url,lo,hi:Response(lo,hi)
        self.download()
        self.assertEqual(self.part.read_bytes(),BODY)
        self.assertEqual(t.load(self.resume)['url'],self.plan['url'])
    def test_first_worker_error_wins(self):
        self.plan['streams']=2
        done=threading.Event()
        def read(url,lo,hi):
            if lo:raise t.Below('original')
            assert done.wait(3),'other worker did not abort'
            raise socket.timeout('secondary')
        self.request.side_effect=read
        with patch.object(t,'Event',return_value=done):
            with self.assertRaisesRegex(t.Below,'original'):self.download()
    def test_disk_guard_is_not_a_network_error(self):
        self.request.side_effect=lambda url,lo,hi:Response(lo,hi)
        def guard():
            if self.request.called:raise PermissionError('disk access')
        with self.assertRaisesRegex(PermissionError,'disk access'):self.download(guard)
        self.request.reset_mock()
        with self.assertRaisesRegex(PermissionError,'disk access'):t.select(123,1,guard,lambda *_:None)
    def test_pause_midstream_only_commits_complete_ranges(self):
        class Pause(Exception):pass
        offsets=[]
        def read(url,lo,hi):
            offsets.append(lo)
            return Response(lo,hi)
        self.request.side_effect=read
        def guard():
            if len(offsets)==2:raise Pause()
        with self.assertRaises(Pause):self.download(guard)
        self.assertEqual(self.part.read_bytes(),BODY[:2*t.M])
        self.download()
        self.assertEqual(offsets,[0,2*t.M,2*t.M])
        self.assertEqual(self.part.read_bytes(),BODY)
    def test_probe_and_manual_read_errors(self):
        def read(url,lo,hi):
            r=Response(lo,hi)
            r.read=r.read1=lambda n:(_ for _ in ()).throw(socket.timeout('test'))
            return r
        self.request.side_effect=read
        with self.assertRaisesRegex(ConnectionError,'read timed out'):t.sample('mock://archive',1,lambda:None)
        with self.assertRaises(ConnectionError):t.select(123,0,lambda:None,lambda *_:None)
if __name__=='__main__':unittest.main()
