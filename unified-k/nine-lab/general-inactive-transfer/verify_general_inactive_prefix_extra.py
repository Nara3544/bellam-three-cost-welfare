from fractions import Fraction as Q
from random import Random
from math import prod

T0, T1, g = Q(454362,100000),Q(448146,100000),Q(204903,250000)
U9=Q(817566823906909671,10**18)
assert U9 < T1/(1+T1) < g

def eta(j): return Q(j,j+1)**(j+1)
def ab(a,s,ratios,h):
    q = prod(1-x for x in a)
    Y,P,p = 1-s,Q(1),Q(0)
    w=h*s
    terms=[]
    for i,x in enumerate(a):
        terms.append((x*Y,1-Y+p-w,1-P*Y,p-Y+P*Y))
        p+=x*Y
        P*=1-x
        if i!=len(a)-1: Y*=ratios[i]
    return q,w,1-q*(1+p-w),1-P*Y,terms

rnd=Random(44)
cases=debit=0; prefix_credit=0
for r in range(1,5):
    j0,j1=7-r,8-r
    e1=eta(j1)*T1-eta(j0)*T0
    e2=eta(j1)*T1*T1-eta(j0)*T0*T0
    assert e1<0 or (e1>=0 and e2<=T0-T1)
    print('transfer',r,e1,e2)
    for _ in range(200):
        a=[Q(rnd.randrange(1,100),1000) for i in range(r)]
        s=Q(rnd.randrange(1,750),1000)
        ratios=[Q(rnd.randrange(900,1001),1000) for i in range(r-1)]
        h=Q(rnd.randrange(1,601),1000)
        q,w,mm,c,terms=ab(a,s,ratios,h)
        A=1-h
        if not (A*s > mm/(T1*q)): continue
        z=(1-g)*(1+T1)
        delta=(1-z)*mm+z*a[-1]*c
        assert delta>0
        for idx,(W,D,U,G) in enumerate(terms):
            assert D>=U-w>0 and A*U>=A*s and mm>=q*w and 0<=G<D and q*D<=1
            assert 0<=w*A*U/((mm/q)*D)<=1
            assert -((T0-T1)*(1+G/D)) + (e2 * w *A*U /(mm/q) - e1*w)/D <=0
            d_full=G*(1-z+delta/(q*D))/D
            d_simple=G*(1-z+delta)/D
            assert d_full>=d_simple>=0
            P=Q(1); Y=1-s; prefix_mean=q*w
            for ll in range(idx):
                P*=1-a[ll]
                prefix_mean+=q*a[ll]/P*(1-P*Y)
                Y*=ratios[ll]
            assert P==1 if idx==0 else 0<P<1
            zi=z/2
            assert mm>=prefix_mean and mm-prefix_mean>=a[-1]*c
            di=mm-zi*prefix_mean
            Bi=T1+zi-di/(q*D)
            assert Bi<=T1+z-delta/(q*D)
            prefix_credit+=1
            for child_fraction in (Q(1,2),Q(4,5),Q(1)):
                u=1+(T1-Q(3,100)); rr=(1-g)*u
                # Generic positive-prefix bound: assume an original cost/mean >= aligned.
                D_real= q*D*child_fraction
                actual=(u-1)+rr-(1-rr)*(mm+Q(1,100))/D_real-rr*a[-1]*c/D_real
                B=T1+z-delta/(q*D)
                assert max(0,actual)<=max(0,B)
                if B>0:
                    # Verify optimizer of the clipped low coefficient on exact grid.
                    t=B/T1
                    etanew=eta(j1) if t>=Q(j1,j1+1) else t*(1-t/j1)**j1
                    assert all(p**j1*min(j1*(1-p),t)<=etanew for p in (Q(i,32) for i in range(33)))
                    debit+=1
            cases+=1
print('PASS exact cap and transfer',cases,'active-coordinate branch comparisons,',debit,'credit/cap checks,',prefix_credit,'prefix-specific debit checks')
