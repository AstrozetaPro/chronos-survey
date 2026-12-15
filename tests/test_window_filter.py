from pathlib import Path
from unittest.mock import patch
import sys,sqlite3,tempfile
sys.path.insert(0,'outputs/Chronos-M')
import survey_windows as sw
with tempfile.TemporaryDirectory(dir=sw.WORK) as tmp,sqlite3.connect(':memory:') as db:
    db.executescript('create table tiles(provider text,ra real,dec real,lo integer,hi integer,done integer);create table meta(key text primary key,value text);')
    db.executemany('insert into tiles values(?,?,?,?,?,?)',[('sdwide',.1,0,53666,53666,0),('sdwide',3,0,53666,53666,0),('sdwide',3,0,53666,53666,1),('sdwide',3,0,53688,53698,0)])
    out=Path(tmp)/'catalogue-checks';out.mkdir()
    f=out/'window-sdwide-53665-53685.csv'
    f.write_text('ra,dec\n359.95,0\n')
    def status():return [a[0] for a in db.execute('select done from tiles order by rowid')]
    with patch.object(sw,'WORK',Path(tmp)),patch.object(sw,'WINDOWS',{('sdwide',53665,53685):1}):
        sw.apply(db)
        assert status()==[0,2,1,0]
        sw.apply(db)
        assert status()==[0,2,1,0]
        f.write_text('ra,dec\n')
        sw.apply(db)
        assert status()==[0,0,1,0]
    print('PASS sky wrap, valid windows, count mismatch, reversible filter, preserve completed tasks')
