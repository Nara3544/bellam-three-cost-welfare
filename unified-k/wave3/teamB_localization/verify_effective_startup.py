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
        ('-err+max(0,l-logone(l))','-err-6000+max(0,l-logone(l))'),
        ('41*U//10,0,20*U','41*U//10,U//100,20*U')] if py else
       [('if(beta<U){','if(false && beta<U){'),
        ('-error+max<I>(0,l-logone(l))','-error-6000+max<I>(0,l-logone(l))'),
        ('41*U/10,0,20*U','41*U/10,U/100,20*U')])
s=source.read_text()
for old,new in edits:
    assert s.count(old)==1
    s=s.replace(old,new)
assert F(8,3)/(59*F(405,100))>F(1,100)
assert F(1,100)**2/(2*44)>F(1,10**6)
assert F(54,16)+1<6
g=F(801504,10**6)
assert g/(1-g)+F(1,10**6)<F(501,124)
assert F(1121,1000)/F(1869,1000)<F(7,10)
assert F(3,10)*F(1,4)/F(2121,1000)>F(3,100)
err=F(7,3*10**8-3)
assert (1-g)*(1-g-err)>F(1,26) and 26*err<F(1,10**6)
err=4*F(2121,1000)/225000000
assert (1-g)*(1-g-err)>F(1,26) and 26*err<F(1,10**6)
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
