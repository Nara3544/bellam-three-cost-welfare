"""Exact endpoint checks for GRID.md."""
from fractions import Fraction as F
H=F(2119,1000)
U=F(2121,1000)
w=F(134,1000)
p=F(56,100)
g=F(801504,10**6)
h=(1-w)/87000
assert (H-1)/(H-w)>p
assert 1/(2*U)+1/(6*U**2)+1/(12*U**3)>F(28,100)
r=F(473,1000)
assert r*H>1
assert (U-1)/(H-w)**2/(1-h/(H-1))<F(286,1000)
assert (1-p)/2*(F(1,5)+g*h/(1-w))<r*w
assert (1-p)/2*(F(1,5)+g*(1+h/(1-w)))+F(286,1000)*(1-w)<r
err=r*h
assert err < F(12,100000)*(1-g)*(1-g-err)
print('PASS grid',87000)
