"""Rational tests at nonstationary points. Differentiate the expanded prefix sums."""
from identity import J,Q,rows,measures
import random,subprocess,sys

def derivatives(x):
    _,r,*vec=x
    m=x[0]
    assert len(vec)==m+1
    def direction(inds):
        rr,*a=[J(Q(t,256),int(i in inds)) for i,t in enumerate(x[1:])]
        K=a.pop()
        q,C,d,W,M=rows(rr,a,K)
        return 1+q[-1]-W(m,1)[0]
    base=[direction([i]) for i in range(m+2)]
    yield base[0].x
    h={}
    for i in range(m+2):
        yield base[i].y
        for j in range(m+2):
            if i==j:yield base[i].z
            elif i<j:
                h[i,j]=(direction([i,j]).z-base[i].z-base[j].z)/2
                yield h[i,j]
            else:yield h[j,i]

def check(r,a):
    m=len(a)
    q,C,d,_,_=rows(r,a,Q(1))
    mu=measures(q,a)
    h=[sum(w for t,w in p)-1 for p in mu]
    e=[sum(t*w for t,w in p)-1 for p in mu]
    H=h[0]; G=sum(x*(1+e[i+1]) for i,x in enumerate(a))
    K=(C+d*H)/G
    b=d/K
    Qm=q[-1]; A=sum(a)
    _,_,_,W,M=rows(r,a,K)
    assert W(m,1)[0]==1+Qm
    def der(j):
        q1,_,_,W1,_=rows(J(r,int(j==0)),[J(t,int(i+1==j)) for i,t in enumerate(a)],K)
        return (1+q1[-1]-W1(m,1)[0]).y/K
    tail=Q(0)
    U=Q(0);L=(G+A*H/K)/(1+r)
    for j in range(m,0,-1):
        t=a[j-1]
        part=Q(0);inc=Q(0)
        for x,w in mu[j]:
            y=t*(1-x)
            n,np,_=M(j-1,y)
            part+=w*((1-x)*W(j-1,x+y)[1]+x*(n+y*np))/K
            tmp=w*t*x/(q[j-1]+y)**2
            inc-=tmp*W(j-1,y)[0]/K
            U+=tmp
        assert der(j)==(G+(Qm+t)*H/K)/(1-t)-part-tail
        if b<=r:
            p=q[j-1]-r
            up=1+(p*p-sum(y*y for y in a[:j-1])-2*b)/(2*q[j-1])
            up+=e[j]+((1+max(a))*p+b/q[j])*h[j]
            assert part+tail<=up
        tail+=inc
    assert der(0)==L-tail
    assert max(H*H/G,A/(r*Qm))<=U<=H/r
    u=a[0];v=a[-1];Z=r+u;D=Qm-v
    Hprime=sum(w*Z*x/(Z-u*x)**2 for x,w in mu[1])
    assert der(1)-der(0)==C*Z*(1+H)/(K*(1-u)*(1+r))+b*Hprime-(1+e[1])
    if b<=r:
        assert 0<=b*U-tail<=min(G-2*r*H+r*r*U,(A/Qm)**2*(G-u*(1+e[1])))/2
    if m>1:
        U0=v/D**2+sum(w*u*x/(Z-u*x)**2 for x,w in mu[1])
        assert (A-u-v)/(Z*D)+(G-A-u*e[1])/Qm**2<=U-U0<=(h[1]-v/D)/Z
    return int(b<=r)

def run(executable):
    rng=random.Random(915137)
    count=active=0
    for m in range(1,7):
        for k in range(9):
            r=Q(rng.choice([1,2,5,8,17,32,64,99]),256)
            a=[Q(rng.randint(1,128 if k<3 else 31),256) for i in range(m)]
            if k==6:a=[a[0]]*m
            if k==7:a.sort(reverse=True)
            if k==8:a.sort()
            active+=check(r,a)
            count+=m+2
    print('PASS C1, C4, first width, moments',count,'rational residuals, active',active,'of',6*9)
    cases=[]
    for m in range(2,7):
        for k in range(2):
            cases.append([m,rng.randint(1,72)]+[rng.randint(1,86) for i in range(m)]+[rng.randint(800,1700)])
    data=''.join(' '.join(map(str,x))+'\n' for x in cases)
    lines=subprocess.check_output([executable],input=data,text=True).splitlines()
    assert len(lines)==len(cases)
    count=0
    for x,line in zip(cases,lines):
        v=[Q(float.fromhex(a)) for a in line.split()]
        exact=list(derivatives(x))
        assert len(v)==len(exact)*2
        for t,l,h in zip(exact,v[::2],v[1::2]):assert l<=t<=h
        count+=len(exact)
    print('PASS total, gradient and Hessian',count,'rational entries in',len(cases),'tests')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(sys.argv[1])
