"""Integer/rational checks for the sharp universal cutoff of R(X) <= exp(X)-1-X.
Use the values of the original expressions on grids and exact Bernstein interpolation.
"""
from fractions import Fraction as F
from math import factorial,comb

def bern(k,n,t):return comb(n,k)*t**k*(1-t)**(n-k)

def invert(n):
    rows=[[bern(j,n,F(i,n)) for j in range(n+1)]+[F(i==j) for j in range(n+1)] for i in range(n+1)]
    for i in range(n+1):
        r=rows[i]
        assert r[i]
        rows[i]=[x/r[i] for x in r]
        for j in range(n+1):
            if i==j:continue
            r=rows[j]
            rows[j]=[x-r[i]*z for x,z in zip(r,rows[i])]
    assert all(x==(i==j) for i,r in enumerate(rows) for j,x in enumerate(r[:n+1]))
    return [r[n+1:] for r in rows]

def taylor(t,n):return sum(t**i/factorial(i) for i in range(n+1))
def lower(x):
    D=F(8,5)*x
    e=taylor(D,5)
    upper=e+5*D**6/factorial(6)
    return e/2-D-(F(1,3)-D/12+D**2/60)*(2*upper-2-2*D-D**2)-F(1,5)
def second(x,y):
    D=F(8,5)*x
    a=D*y
    d=D-a
    l=D/3-D**2/12
    return D**2*(F(1,8)+l*(1-l))-(1+a)*(2*d-(3-a)*(1-taylor(-d,6)))

def grid():
    n=8
    points=[F(i,n) for i in range(n+1)]
    inv=invert(n)
    def change(v):return [sum(x*y for x,y in zip(row,v)) for row in inv]
    b1=change([lower(x) for x in points])
    b2=[change([second(x,y) for y in points]) for x in points]
    b2=[change(row) for row in zip(*b2)]
    b2=list(zip(*b2))
    # Extra checks away from interpolation nodes and reconstruction on all grid points.
    for x in [*points,F(3,13),F(11,14)]:
        assert sum(v*bern(i,n,x) for i,v in enumerate(b1))==lower(x)
        for y in [*points,F(4,9),F(10,11)]:
            assert sum(v*bern(i,n,x)*bern(j,n,y) for i,row in enumerate(b2)
                       for j,v in enumerate(row))==second(x,y)
    assert min(b1)>0
    assert all(x>=0 for row in b2 for x in row)
    positive=[x for row in b2 for x in row if x>0]
    assert len(positive)==71
    print('PASS -F prime minus 1/5, Bernstein degree 8, minimum',min(b1))
    print('PASS upper 1/8, Bernstein bidegree (8,8), positive',len(positive),'zero',
          81-len(positive),'smallest positive',min(positive))

def exponential(x):
    assert 0<=x<=2
    n=66
    low=taylor(x,n)
    return low,low+x**(n+1)/factorial(n+1)/(1-x/(n+2))

def bracket():
    s='159362426004004009232304187587516024178900242481885'
    step=10**(len(s)-1)
    l=F(int(s),step);h=l+F(1,step)
    assert exponential(F(8,5))[1]<5
    assert exponential(l)[0]*(2-l)>2 and exponential(h)[1]*(2-h)<2
    print('PASS tau bracket',str(int(s))+'/'+str(step),str(int(s)+1)+'/'+str(step))

def reverse():
    # X=2, one step a=1/20 followed by n equal steps b=13/200000.
    n=30000
    B=200000
    t=13
    s=10**25
    assert F(1,20)+n*F(t,B)==2
    m=R=0
    for j in range(1,n):
        # Alpha <= (1-b^2 E2/(1+b)^2)/(1+b); use lower m/s.
        num=B*((B+t)**2*s-t*t*m)
        den=(B+t)**3*s
        assert num>0
        R=(R*B*B+j*t*t*s)*den//(B*B*num)
        m=(j*j*(t*s+(B-2*t)*m)*den)//((j+1)**2*B*num)
        assert 0<=m<=s
    a=F(1,20)
    alpha=(1-(a/(1+a))**2*F(m,s))/(1+a)
    lower=(F(R,s)+a*(2-a))/alpha
    margin=lower+3-exponential(F(2))[1]
    assert margin>F(66,10**6)
    print('PASS explicit reversal X=2, m=30001, first 1/20 then 30000 x 13/200000, margin above',
          str(F(margin*10**12//1,10**12)))

def main():
    if not __debug__:raise ValueError('requires assertions')
    grid()
    bracket()
    reverse()
if __name__=='__main__':main()

