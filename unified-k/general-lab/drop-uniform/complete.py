"""Check both recorded covers. --fresh recomputes all 30 original slices."""
import hashlib, re, subprocess, sys, tempfile
from pathlib import Path
from fractions import Fraction as F
if not __debug__: raise RuntimeError('assertions required')
base=Path(__file__).resolve().parent
src=base/'verify_order_split_drop_uniform.cpp'
digest=hashlib.sha256(src.read_bytes()).hexdigest()
assert digest=='a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f'
assert hashlib.sha256((base/'resume.py').read_bytes()).hexdigest()=='17bb4d64092205ab58e12a2657db655570cf6089f8707f5ecab042d0a752426a'
subprocess.run([sys.executable,'-B',str(base/'replay.py'),'--archive-only'],check=True,stdout=subprocess.PIPE)
counts={int(j):int(n) for j,n in re.findall(r'^PASS (\d+) (\d+)$',(base/'TRANSCRIPT.md').read_text(),re.M)}
log=(base/'../original-split/reproductions/results.log').read_text()
assert digest in log
middle=range(7,11)
for j in middle:
    n,=re.findall(rf'^dropuni {j} +-> PASS {j} (\d+) ',log,re.M)
    assert int(n)==counts.setdefault(j,int(n))>0
assert set(counts)==set(range(30))
folder=base/'checkpoints/dd6ad30e2aeb8b3fff855697eadef1d12ee3be437e4f33d2ba34d89a763a852c'
lines=(base/'resume.log').read_text().splitlines()
expected=[]
end=F(1,8)
total=0
for j in range(30):
    parts=64 if j in middle else 1
    subtotal=0
    for p in range(parts):
        assert end==F(1,8)+F(j*parts+p,16*parts)
        end+=F(1,16*parts)
        if parts==1: subtotal=counts[j]
        else:
            line=(folder/f'{j}-{p}.txt').read_text().strip()
            subtotal+=int(re.fullmatch(rf'PASS {j} ([1-9][0-9]*)',line)[1])
            expected.append(f'piece {j} {p} {subtotal}')
    if parts>1: expected.append(f'PASS slice {j} {subtotal}')
    total+=subtotal
assert end==F(2) and sorted(lines)==sorted(expected)
print('PASS records: unsplit',sum(counts.values()),'resumed',total,flush=True)
if sys.argv[1:]==['--fresh']:
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'check'
        subprocess.run(['clang++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',src,'-o',exe],check=True)
        for j in range(30):
            line=subprocess.check_output([exe,str(j)],text=True).strip()
            assert line==f'PASS {j} {counts[j]}',line
            print(line,flush=True)
else: assert len(sys.argv)==1
