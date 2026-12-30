"""Rational checks for all-order positivity and the geometric contraction.

Uses the exported small-coordinate boxes, the original m=8..35 finite
enclosures, and the common domain for all larger m. No sampling of p.
"""
import csv,sys,re
from math import prod
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parents[1]

def decimal(x,places=18,upper=False):
    scale=10**places
    n=x*scale
    k=-(-n//1) if upper else n//1
    return str(k//scale)+'.'+str(k%scale).zfill(places)
def small():
    with (root/'small/coordinates.csv').open() as f:
        boxes={i:{} for i in range(1,8)}
        for row in csv.DictReader(f):
            n=int(row['m'])
            l,h=map(F,[row['lower'],row['upper']])
            assert 0<l<=h and h-l<=F(2,10**50)
            boxes[n][row['coordinate']]=(l,h)
    return boxes

def braced(m,d):
    al,ah=zip(*(d['a'+str(i)] for i in range(1,m+1)))
    rl,rh=d['r']
    assert all(x<y for x,y in zip(ah,al[1:]))
    lo=al[0]/(al[0]+rh)*(1-prod(1-x for x in al[1:-1]))
    hi=ah[0]/(ah[0]+rl)*(1-prod(1-x for x in ah[1:-1]))
    return rl,rh,sum(ah),al[0],ah[0],al[-1],ah[-1],lo,hi

def tables(log):
    lines=(log/'finite.txt').read_text().splitlines()
    assert lines[-1]=='PASS m=7..191 count=185'
    for m in range(8,36):
        line=lines[m-7]
        assert line.startswith(f'PASS m={m} k={m+1} ')
        def get(key):
            z=re.search(' '+key+r'=\[([.0-9e+-]+),([.0-9e+-]+)\]',line)
            # Source prints binary64 using %.17g. Widen instead of taking
            # the printed last place literally.
            l,h=F(z[1]),F(z[2]);assert 0<l<=h<1
            return l-F(1,10**13),h+F(1,10**13)
        rl,rh=get('r');A=get('A')[1]
        ul,uh=(v/m for v in get('ma1'))
        vl,vh=(v/m for v in get('mam'))
        yield m,rl,rh,A,ul,uh,vl,vh

def tau(t,v):
    return min(t,t-t*(t-v)/2+t**3/6)
def validate(rl,rh,A,ul,uh,vl,vh):
    b=vh/rl;Q=rh+A
    assert 0<rl<=rh and 0<A<F(3,5) and Q<1
    assert 0<=ul<=uh<=vh and 0<=vl<=vh<=F(1,3)
    # Lower L at the far endpoint.
    J=1-A-b*A*(A+Q*Q)
    assert J>0,J
    if A-ul-vl<=0:return J,F(1)
    low=F(1)
    for i in range(64):
        x=(A-ul-vl)*i/64
        p=(A-ul-vl)*(i+1)/64
        t=tau(A-ul-vl-x,vh)
        q=rh+p
        l=1-p-b*p*(p+q*q)
        g=(1-p/2)*(1-t)*l-t*(1+b*(q+p+q*q))
        low=min(low,g)
        assert g>0,(i,g)
    return J,low

def run(log):
    d=small()
    minima=[F(1),F(1)]
    rates={}
    def add(*v):
        for i,z in enumerate(validate(*v)):minima[i]=min(z,minima[i])
    for m,q in d.items():
        r,s,A,u,U,v,V,l,h=braced(m,q)
        add(r,s,A,u,U,v,V)
        rates[m]=l,h
        if m<=2:assert l==h==0
        if m>=3:assert 0<l<=h<F(14,125)
        print(f'm={m} rho=[{decimal(l,32)},{decimal(h,32,True)}]')
    assert all(rates[j][1]<rates[j+1][0] for j in range(2,6))
    assert (rates[6][0]-rates[7][1])*6*7>F(1,100)
    assert all(((j+1)*rates[j+1][0]-j*rates[j][1])*j*(j+1)>F(1,10) for j in range(2,7))
    worst=F(0)
    for m,rl,rh,A,ul,uh,vl,vh in tables(log):
        add(rl,rh,A,ul,uh,vl,vh)
        s=A-ul-vl
        e2=(s*s-(uh+vh)*s+(m-2)*ul*vl)/2
        t=s-e2+s**3/6  # increasing in s for the expression after substitution
        row=uh/(rl+uh)*t
        assert 0<s<1 and row<rates[7][0],(m,float(row))
        worst=max(worst,row)
    print('PASS m=8..35 upper rho',decimal(worst,12,True))
    # The large common box uses the analytical strict A<.6. Its numerical
    # upper .59 comes from the scalar covers and is checked below.
    z=F(1,16);v=F(4,5*36);u=F(2,5*36)
    A=F(59,100)
    for line in (log/'finite.txt').read_text().splitlines()[36-7:-1]:
        r,a=[re.search(' '+k+r'=\[([.0-9e+-]+),([.0-9e+-]+)\]',line) for k in ['r','A']]
        assert F(r[1])>z+F(1,10**12) and F(r[2])<F(1,10)-F(1,10**12)
        assert F(a[2])<A-F(1,10**12)
    line=next(x for x in (log/'station_uniform.txt').read_text().splitlines() if x.startswith('shrunk m>=192'))
    R=re.search(r' r\[([.0-9e+-]+),([.0-9e+-]+)\]',line)
    assert F(R[1])>z+F(1,10**12) and F(R[2])<F(1,10)-F(1,10**12)
    assert F(re.search(r' A\[([.0-9e+-]+),([.0-9e+-]+)\]',line)[2])<A-F(1,10**12)
    add(z,F(1,10),A,0,u,0,v)
    b=u/(z+u)*A
    assert b<rates[7][0]
    print('PASS m>=36 upper rho',decimal(b,12,True))
    print('PASS all J >',decimal(minima[0],6),'all ratio margins >',decimal(minima[1],6))
    print('PASS all orders at all optimal staircases, sharp global factor at m=6, sharp m>=7 at m=7')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else root/'logs')
