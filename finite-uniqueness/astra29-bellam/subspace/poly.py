"""Integer polynomial derivatives underlying the four control values."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from symbolic import P,vars_,clear


def coeff(f,x,k):
    return P({tuple(t for t in m if t!=x):b for m,b in f.t.items() if m.count(x)==k})


def parts():
    t,z,d,l=vars_('t z d l')
    y=1-t
    h=1-d*t
    X=(t*(2*t-1-d*t*t)-z*y)*l*l
    Y=-y*t*(2-d*t)*l*l
    # Scaled by Z^2, Z and 1 respectively.
    A={'t':-z*y,'z':z,'d':1-d,'l':(t*(1-d)-z*y*d)*l*l}
    E=(1-2*d)*X+d*X.diff(A)
    G=(2-d)*Y*z-X+d*z*Y.diff(A)
    H=y-y*Y.diff({'t':1,'l':d*l*l})
    def split(B):
        assert max(m.count('l') for m in B.t)==3
        g=clear(B,'l',h)
        x=coeff(g,'t',0)
        R=g-x*h**3
        assert max(k.count('t') for k in R.t)<=4 and not coeff(R,'t',0).t
        return [x]+[coeff(R,'t',k) for k in range(1,5)]
    return [split(B) for B in (E,G,H)]


def fmt(f,letters='zd'):
    if not f.t:return 'I(0)'
    if not letters:
        assert list(f.t)==[()]
        return 'I('+str(f.t[()])+')'
    x=letters[0]
    n=max(m.count(x) for m in f.t)
    y=fmt(coeff(f,x,n),letters[1:])
    for i in range(n-1,-1,-1):
        v=coeff(f,x,i)
        y='('+y+'*'+x+('+'+fmt(v,letters[1:]) if v.t else '')+')'
    return y


def header():
    return '\n'.join('  {'+', '.join(map(fmt,f))+'},' for f in parts())+'\n'


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    print(header(),end='')
