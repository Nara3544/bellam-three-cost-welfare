"""Independent calculations used as cross-checks, outside the proof cover."""
from pathlib import Path
import os, subprocess, sys
root=Path(__file__).resolve().parents[1]
os.chdir(root)
(root/'results').mkdir(exist_ok=True)
(root/'.build').mkdir(exist_ok=True)
rows=[]
for args in [('trans.py',), ('identity.py','100'), ('testing.py','90'), ('test_values.py',)]:
    print('Checking',args[0],flush=True)
    row=subprocess.run([sys.executable,'-B','tests/'+args[0],*args[1:]],check=True,stdout=subprocess.PIPE,text=True)
    rows.append(row.stdout)
    print(row.stdout.strip(),flush=True)
(root/'results'/'tests.log').write_text(''.join(rows))
