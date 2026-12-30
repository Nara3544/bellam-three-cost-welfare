"""Independent check by nodal evaluations and Lagrange interpolation.
The checker does not import propose.py, verify.py or interval code."""
from math import comb,lcm
from fractions import Fraction as F
import sys,json
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
def lagrange(n,left):
    # Numerator of the j-th nodal basis at (left+z/(1+z))/2,
    # after clearing the common positive denominator 2**n * n! * (1+z)**n.
    ans=[]
    for j in range(n+1):
        x=[(-1)**(n-j)*comb(n,j)]
        for k in range(n+1):
            if j==k:continue
            a=left*n-2*k;b=a+n
            x=[a*h+b*l for h,l in zip(x+[0],[0]+x)]
        ans.append(x)
    return list(zip(*ans))
def apply(weights,data):
    return [[sum(v*w for v,w in zip(row,coeff)) for coeff in weights] for row in data]
def both(n):
    return lagrange(n,0)+lagrange(n,1)
def read(d):
    assert d['n']==18 and d['m']==6 and d['scale']==10**12
    def variable(a,y):
        assert len(a)==19 and all(len(row)==7 and all(type(w)==int for w in row) for row in a)
        # common denominator of the coefficients when y is fixed
        return [sum(v*y.numerator**j*y.denominator**(6-j) for j,v in enumerate(row)) for row in a]
    def evaluate(a,t,der=False):
        n=t.numerator;b=t.denominator
        if der:a=[j*v for j,v in enumerate(a)][1:]
        z=0
        for j,c in enumerate(a[::-1]):z=z*n+c*b**j
        return F(z,b**(len(a)-1)*den)
    for j in range(52):
        y=F(j,51);p=y/7
        den=d['scale']*y.denominator**6
        mat=[variable(d['coeff'][k],y) for k in 'PVDUS']
        P,v0,d0,u0,s0=[evaluate(a,F(0)) for a in mat]
        assert (P,d0,s0)==(1,0,0)
        e=F(d['eps'][0]);r=F(68,1000)+p*F(151,1000)
        A=F(573,1000)-p*F(453,1000)
        qf=lambda t:r+A*(F(17,32)*t+F(11,16)*t*t-F(7,32)*t**3)
        df=lambda t:A*(F(17,32)+F(11,8)*t-F(21,32)*t*t)
        Q=qf(F(1));K=F(101,25)+F(89,25)*p
        P1=evaluate(mat[0],F(1));S1=evaluate(mat[4],F(1))
        for i in range(36):
            t=F(i,35)*(1-p)
            q=qf(t);Z=qf(t+p);a=Z-q;Y=Q-Z
            w=a/p if p else df(t);z=q+a*(1-Y)
            vals=[evaluate(b,t) for b in mat]
            if p:
                dev=[(evaluate(b,t+p)-v)/p for b,v in zip(mat,vals)]
            else:dev=[evaluate(b,t,True) for b in mat]
            B,V,D,U,S=vals
            db,dv,dd,du,ds=dev
            # All expressions are multiplied by positive factors as needed.
            yield i,j,[e,w,1-a,z,e+db+w*B,e-db-w*B,P1-e,
              1+r-(u0+1+Q)*(P1+e),(v0+1+Q)*(P1-e)-(1+r),
              dv-w*(Z*K-V),
              z**3*(dd-w*(-2+a+a*a*Y/z)*D-2*w*a*Z*V/z**3),
              w*(Z*K-U-(1-a)*(q+a/2)*D)-du,
              U-a*(q+a/2)*D, q*Z*(w*Y/Z*(U/q-a*D/2)-ds),
              r*(S1-(v0+1+Q)+A*(K-v0/r))]
def verify(d):
    steps=[[[None]*52 for _ in range(36)] for _ in range(15)]
    for i,j,out in read(d):
        assert len(out)==15
        for k,v in enumerate(out):steps[k][i][j]=v
    wx,wy=both(35),both(51)
    count=0
    for row in steps:
        den=lcm(*(v.denominator for s in row for v in s))
        table=[[v.numerator*(den//v.denominator) for v in r] for r in row]
        theta=apply(wx,zip(*apply(wy,table)))
        assert len(theta)==104 and all(len(x)==72 and min(x)>0 for x in theta)
        count+=len(theta)*len(theta[0])
    print("PASS nodal identities, 1872 points, bidegree (35,51), positive homogeneous coefficients",count)
if __name__=='__main__':verify(json.loads(Path(sys.argv[1]).read_text()))
