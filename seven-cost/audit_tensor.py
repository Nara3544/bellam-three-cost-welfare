"""Physical reserve/tree cross-check of selected Bernstein values.
Use with binary streams coarse.dat, fine.dat from the two published generators.
Python 3.10+, native 64-bit signed long long. No solver or NumPy.
"""
from fractions import Fraction as F
from math import prod,comb
from array import array
if not __debug__: raise RuntimeError("enable assertions")
def force(z,K):
    a,s=z[:6],z[6]; x=1-s
    P=[prod(1-u for u in a[:i]) for i in range(7)]; q=P[-1]
    c=[F(0)]+[1-p*x for p in P[1:]]
    mass=[q]+[q/t-q/u for u,t in zip(P,P[1:])]
    U=[1-p*x for p in P[:-1]]
    mu=sum(r*f for r,f in zip(c,mass))
    gain=lambda v:sum(f*max(0,v-r) for r,f in zip(c,mass))
    D=[gain(u)/q for u in U]
    def h(v):
        return K+(sum(mass[i]*(v-c[i])*h(c[i]) for i in range(1,7) if c[i]<v)-mu)/gain(v)
    T=1-sum(mass[i]*(1-c[i])*h(U[i-1]) for i in range(1,7))
    # Independently compare correction to the physical tree.
    B=F(1);L=F(0); queue=[(F(1),F(1))]
    for v,w in queue:
        for i in range(1,7):
            if v<=c[i]:continue
            delta=mass[i]*(v-c[i])
            child=c[i]-delta/sum(mass[:i])
            wt=w*delta/gain(child)
            B+=mu*wt; L+=w*delta;queue.append((child,wt))
    assert len(queue)==33
    J=[mu]
    for i in range(5):
        J.append((1-a[i])*J[i]+q*a[i]*K*D[i+1])
    def branch(i,y):
        ans=0
        for j in range(i):
            t=a[j]*prod(1-u for u in a[j+1:i])*(x-y)
            g=a[j]*x-t
            ans += prod(D[j+1:i])*g*D[j]/(D[j]+t)*(branch(j,t)+prod(D[:j])*J[j]*g/D[j+1])
        return ans
    C=sum(prod(D[i+1:])*a[i]*x*branch(i,0) for i in range(6))
    assert C>0 and (B-K*L)*prod(D)==T*prod(D)+C
    return T*prod(D)
shape=[9,8,7,6,5,4,8]
def evaluate(arr,u):
    den=1
    for k,t in reversed(list(zip(shape,u))):
        d=k-1; r=t.numerator; s=t.denominator
        w=[comb(d,j)*r**j*(s-r)**(d-j) for j in range(k)]
        den*=s**d
        arr=[sum(p*q for p,q in zip(arr[i:i+k],w)) for i in range(0,len(arr),k)]
    assert len(arr)==1
    return F(arr[0],den)
for mode in ("coarse","fine"):
    data=array('q')
    with open(mode+'.dat','rb') as stream:
        data.fromfile(stream, prod(shape)); assert not stream.read(1)
    for h in (0,1,2):
        u=[F(2*i+h+1,3*i+2*h+4) for i in range(7)]
        if mode=="coarse":
            assert data[7]%100000==0 and data[7]>0
            K=F(462573,100000);z=u;scale=data[7]
        else:
            K=F(46257295580142,10**13);scale=1<<60
            z=[(c+2600100*(2*t-1))/10**8 for c,t in zip(
                [5630308,7157420,8265670,9060784,9686575,10241737,8667352],u)]
        err=force(z,K)*scale-evaluate(data,u)
        assert 0<=err<1
        print("PASS",mode,h,"scaled rounding error ×1000000 rounded down",int(err*10**6))
