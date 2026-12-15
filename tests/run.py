"""Execute each offline test in a separate interpreter from the project root."""
from pathlib import Path
import os
import subprocess
import sys

root=Path(__file__).resolve().parents[1]
os.chdir(root)
Path('work/chronos-m').mkdir(exist_ok=True,parents=True)
files=sorted(Path('tests').glob('test_*.py'))
failed=[]
for path in files:
    print(path, flush=True)
    if subprocess.run([sys.executable,'-B',str(path)]).returncode:
        failed.append(str(path))
if failed:
    sys.exit('Failed: '+', '.join(failed))
print(f'{len(files)} test files passed')
