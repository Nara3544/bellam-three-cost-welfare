"""Replay the strict finite-startup margin with either global checker."""
from pathlib import Path
from fractions import Fraction as F
import subprocess, sys, tempfile

if not __debug__:
    raise RuntimeError('assertions required')
root=Path(__file__).resolve().parents[3]/'continuous'/'global'
assert sys.argv[1:] in ([],['--python'])
py=bool(sys.argv[1:])
source=root/('startup_independent.py' if py else 'startup_check.cpp')
edits=([('if beta<U:', 'if False and beta<U:'),
        ('-err+max(0,l-logone(l))','-err-1000000+max(0,l-logone(l))'),
        ('41*U//10,0,20*U','41*U//10,66*U//1000,20*U')] if py else
       [('if(beta<U){','if(false && beta<U){'),
        ('-error+max<I>(0,l-logone(l))','-error-1000000+max<I>(0,l-logone(l))'),
        ('41*U/10,0,20*U','41*U/10,66*U/1000,20*U')])
s=source.read_text()
for old,new in edits:
    assert s.count(old)==1
    s=s.replace(old,new)
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_startup_length import verify_length
verify_length()
delta=F(12,100000)
g=F(801504,10**6)
assert g/(1-g)+delta<F(501,124)
assert F(54,16)+F(492,100)<F(1,1000)/delta
assert 2*43*F(405,100)<F(1867,100)**2
H=F(2119,1000)
U0=F(2121,1000)
assert (H-1)/(H-F(134,1000))>F(56,100)
assert 1/(2*U0)+1/(6*U0**2)+1/(12*U0**3)>F(28,100)
mesh=F(866,1000*112000)
assert (U0-1)/H**2/(1-mesh/(H-1))<F(251,1000)
assert F(251,1000)+F(22,100)*g+F(22,100)*(F(1,5)+mesh)/F(28,100)<F(59,100)
assert F(122,100)/H<F(59,100)
err=F(59,100)*mesh
assert (1-g)*(1-g-err)>F(1,26) and 26*err<delta
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/source.name
    path.write_text(s)
    if py:
        cmd=[sys.executable,'-IB',str(path)]
    else:
        exe=Path(tmp)/'check'
        subprocess.run(['clang++','-std=c++17','-O3',str(path),'-o',str(exe)],check=True)
        cmd=[str(exe)]
    subprocess.run(cmd,check=True)
