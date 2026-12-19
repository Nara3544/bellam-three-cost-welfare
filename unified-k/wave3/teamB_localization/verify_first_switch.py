"""Check first-switch inequalities before invoking stationarity."""
from fractions import Fraction as Q
from itertools import combinations

def check(c, f):
    q=f[0]
    F=[sum(f[:i+1]) for i in range(len(c))]
    def profit(i,v):return F[i]*(v-c[i])
    def win(v):return max(range(1,len(c)),key=lambda i:profit(i,v))
    l=win(1)
    if l==1 or q*2<=F[l]:return None
    r=f[1]/q
    o=(F[l]-q)/q
    s=min(F[i]*(c[i]-c[1])/(F[i]-F[1]) for i in range(2,len(c)))
    K=Q(568,125)
    h=sum(x*y for x,y in zip(c,f))/(q*K)
    if not h<c[1] or 1-profit(l,1)/q>h:return None
    H=Y=M=AY=D=B=E=Gsum=X=loss=Q(0)
    ties=0
    L0=L1=Q(0)
    previous=None
    for v in sorted({Q(i,24) for i in range(1,25)}|{c[1]+s}):
        y=v-c[1]
        if y<=0:continue
        j=win(v)
        t=v-profit(j,v)/q
        if t<=h:continue
        w=1+v*v
        g=sum(f[i]*(v-c[i]) for i in range(1,j+1))/q
        assert j<=l and (j==1)==(y<=s)
        assert g+t>=c[1] and t<=c[1]-r*y and g<=o*y
        assert j!=1 or g==r*y
        ell=K*(1-h*(t+g)/t**2)
        if previous is not None: assert ell<=previous
        previous=ell
        L0+=w*ell
        L1+=w*y*ell
        ties+=int(y==s)
        H+=w
        Y+=w*y
        M+=w*y*y
        AY+=w*y*(j==1)
        E+=w*y/t**2
        D+=w*y*(t+g)/t**2
        B+=w*y*(j==1)/t**2
        Gsum+=w*g/t**2
        X+=w*g/t
        loss+=w*y*(c[1]-t)
    if not Y:return None
    assert L0*Y>=H*L1
    a=AY/Y
    assert B<=a*E and c[1]*E<=D
    assert Gsum+(1+r)*B<=(o+(1+2*r-o)*a)*D/c[1]
    assert X>=r*Y/c[1] and r*M<=loss
    assert a*Y<=s*H and M/Y<=a*s+(1-a)*(1-c[1])
    return 1,int(0<a<1),ties

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    total=[0]*3
    for costs in combinations(range(1,10),3):
        c=[Q(0)]+[Q(i,12) for i in costs]
        for cum in combinations(range(5,16),3):
            q,p,t=[Q(i,16) for i in cum]
            row=check(c,[q,p-q,t-p,1-t])
            if row:total=[a+b for a,b in zip(total,row)]
    assert all(total)
    print('PASS',*total)
