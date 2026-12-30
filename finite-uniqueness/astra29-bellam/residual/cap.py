"""Exact scalar maximum for the depth tail on E_m(109/25)."""
from fractions import Fraction as F
from math import isqrt
c=F(109,25)
def root(x,high=False):
    u=10**55
    k=isqrt((x.numerator*u*u)//x.denominator)
    return F(k+int(high),u)
def exp(x):
    assert 0<=x<=F('1.1')
    # 60th-order Taylor. The ratio of successive remaining terms is <1/2.
    t=1
    v=1
    for i in range(1,61):
        t=t*x/i
        v+=t
    return v,v+t*x/61*2
def at(A):
    l,h=exp(A)
    b=1+c
    assert 1+A<l<=h<b and c>A
    r=(l-1-A)/(b-l)
    s=(h-1-A)/(b-h)
    q=r+A
    Q=s+A
    j=r*(c+r*l)**2-Q*(Q+c*s)**2
    k=s*(c+s*h)**2-q*(q+c*r)**2
    assert j<=k and 0<r<s
    return r,s,j,k
def fmt(l,h):
    n=10**35
    x=int((l*n)//1)
    y=-int((-h*n)//1)
    def out(t):return str(t//n)+'.'+str(t%n).zfill(35)
    assert 0<x<y and y-x<=2
    return '['+out(x)+','+out(y)+']'

def run():
    tenth=F(1,10)
    r=F(41,128)
    # alpha <= sqrt(2 C r) - .9 r
    assert r< F('.2')**2*2*c
    b=root(2*c*tenth,True)
    x=root(F('.1')+b/tenth,True)
    assert (b+(c+F('.1'))*tenth)*x<c
    assert x<F('3.1')
    assert exp(F('.7'))[0]>2
    assert (1+tenth)*(exp(F('.7'))[1]-1)-F('.7')<c*tenth
    assert (1+r)*(exp(F('1.1'))[0]-1)-F('1.1')>c*r
    for u in [F(1),F('3.1')]:assert 4*(u+1)>u*u+c
    print('PASS scalar derivative signs and all boundary inequalities')
    a,b=F('.93'),F('.99')
    assert at(a)[2]>0 and at(b)[3]<0
    for _ in range(141):
        x=(a+b)/2
        u,v,j,k=at(x)
        if j>0:a=x
        elif k<0:b=x
        else:raise ArithmeticError("precision")
    r,_,j,_=at(a)
    _,s,_,k=at(b)
    assert j>0>k and F('.23')<r<s<F('.24')
    l=2*(root(r+a)-root(s,True))
    h=2*(root(s+b,True)-root(r))
    assert F('1.21')<l<h<F('1.22')
    for name,x,y in [('r',r,s),('A',a,b),('Q',r+a,s+b),('D',l,h)]:print(name,fmt(x,y))
    print('PASS unique maximizer and sharp depth constant')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run()
