"""Linear-work diagonal upper witnesses with fixed-denominator directed rounding."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('assertions required')
scale=10**16
def down(x):return F(x.numerator*scale//x.denominator,scale)
def up(x):return -down(-x)
def witness(m,K,*,x=F(93644,100000),profile=None):
    s=1-x
    P=[F(1)]
    for i in range(m):
        hazard=(F(5725,10000)+F(1,5)*(F(2*i+1,m)-1))/m
        if profile is not None:
            hazard=profile(F(2*i+1,m)-1)/m
        P.append(down(P[-1]*(1-hazard)))
        assert 0<P[-1]<P[-2]
    a=[1-p/q for p,q in zip(P[1:],P)]
    d=1/P[-1]-1-x*sum(map(down,a))
    assert d>0 and K*s>d
    left=down(K-d/s)
    U=V=W=A=score=F(0)
    chords=[]
    for b,p in zip(a,P[1:]):
        A+=down(b)
        D=s+x*A
        score+=down(b*left)
        right=down((K*D-d+x*(U+p*(V-p*W)))/(s+x*(A+F(m,scale))))
        assert right>=left>=0
        U+=down(b*left)
        V+=down(b*(right-2*left)/p)
        W+=up(b*(right-left)/(p*p))
        if m<=32:
            for h in (P[len(chords)],(P[len(chords)]+p)/2,p):
                t=(P[len(chords)]-h)/(P[len(chords)]-p)
                den=s+x*(sum(a[:len(chords)])+b*t)
                gain=sum(z*(1-h/r)*(l+(u-l)*h/r) for z,r,l,u in chords)
                assert den*(left+(right-left)*t)<=K*den-d+x*gain
            chords.append((b,p,left,right))
        left=right
    value=P[-1]*x*score
    assert value>1,(m,K,value)
    print('PASS chord',m+1,'excess in trillionths',int((value-1)*10**12))
if __name__=='__main__':
    g=F(8015037351341863,10**16)
    witness(16,F(9,2))
    witness(6000,g/(1-g)+F(6,10000))
