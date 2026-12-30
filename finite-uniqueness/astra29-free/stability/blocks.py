"""Exact small checks of (E5), the price thresholds, (W15)-(W17).
See CELLS.md and TWO-SIDED.md. These examples are not needed for the proof.
"""
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from random import Random
from support_check import need

ONE=F(1)
ZERO=F(0)


def auction(seed):
    rng=Random(seed)
    m=3+seed%7
    a=F(1,16)
    T=F(15,32)
    b=[a]+[F(x,320) for x in sorted(rng.sample(range(22,150),m-1))]+[T]
    c=[ZERO]+b[1:]
    C=[(1-T)/(1-u) for u in b]
    f=[C[0]]+[C[i]-C[i-1] for i in range(1,m+1)]
    slots={a}
    for i,(l,r) in enumerate(zip(b,b[1:])):
        if i%3!=seed%3:slots.add(l)
        for _ in range(rng.randrange(3)):
            slots.add(l+(r-l)*F(rng.randrange(1,16),16))
    # Include a positive low-buyer threshold exactly in some slot sets.
    if seed%2:
        slots.add(b[-2])
        slots.add(c[1]-f[1]*(b[-2]-c[1])/C[0])
    slots=sorted(slots)
    def floor(t):
        j=bisect_right(slots,t)
        need(j>0,'initial buyer slot')
        return slots[j-1]

    @lru_cache(None)
    def E(v):
        return sum(fi*max(ZERO,v-ci) for fi,ci in zip(f,c))

    w={v:ZERO for v in slots}
    w[ONE]=ONE
    events={ZERO,T,ONE,2*ONE,*slots,*c}
    edges=[]
    for v in sorted(w,reverse=True):
        for i in range(1,m+1):
            if c[i]>=v:break
            t=c[i]-f[i]*(v-c[i])/C[i-1]
            need(b[i-1]<=t<c[i],'threshold in block')
            u=floor(t)
            cost=w[v]*f[i]*(v-c[i])
            events.add(t)
            edges.append((v,c[i],u,t,cost))
            w[u]+=cost/E(u)
    base=sum(w[u]*E(u) for u in slots)
    need(base>0,'low loss')
    ties=0
    def losses(R):
        nonlocal ties
        actual=ideal=ZERO
        for v,wv in w.items():
            if wv==0:continue
            profit=ZERO
            n=0
            for p in [R]+[ci for ci in c if ci>R]:
                j=bisect_right(c,p)
                score=(v-p)*C[j-1]
                if score>profit:
                    profit=score
                    n=j
                elif score==profit>0:
                    ties+=1
            # Enumerated all potential bids in strictly increasing order.
            loss=sum(fi*max(v-ci,ZERO) for ci,fi in zip(c[n:],f[n:]))
            actual+=wv*loss
            if R>=v:
                ideal+=wv*E(v)
            else:
                ideal+=wv*sum(fi*max(v-ci,ZERO) for ci,fi in zip(c,f) if ci>R)
        predicted=sum(z for v,cost,u,t,z in edges if u<=R<=t)
        if R>=1:predicted+=w[ONE]*E(ONE)
        need(actual-base==predicted,'W16 at all reserve events')
        need(actual<=ideal,'virtual bound')
        return actual,ideal

    # Integrate the projection and bidding gaps for the test reserve N(s)=s^2
    # up to T. This is exactly the second line of W9 before the h term.
    y=sorted(events)
    for r in y:losses(r)
    floor_gap=bid_gap=ZERO
    for r,s in zip(y,y[1:]):
        actual,ideal=losses((r+s)/2)
        if s<=T:
            floor_gap+=(s*s-r*r)*(actual-base)
            bid_gap+=(s*s-r*r)*(ideal-actual)
    need(floor_gap==sum(z*(t*t-u*u) for v,cost,u,t,z in edges),'W6 identity')
    need(floor_gap+bid_gap==sum(z*(cost*cost-u*u) for v,cost,u,t,z in edges),
         'W9 telescoping')
    return len(edges),2*len(y)-1,ties


@lru_cache(None)
def local_price(d,h,M,t):
    # Example K(z) = h min(z,M), with an exact V_n from equal spacings on [0,M].
    best=(1+d)*(t+1)/2
    j=2
    while (t*j+1)/2<best:
        best=min(best,(1+d/j)*(t*j+1)/2)
        j+=1
    n=2
    while (t+n)/4<best:
        V=h*(M*(1-M)+M*M*F(n-2,2*(n-1)))
        best=min(best,((1+d)/2-V)*(t+n))
        n+=1
    return best


def arrays():
    prices=[F(v) for v in ('.0004','.04','.09','.45','1.6','2','10','50')]
    params=[('0.1','.646','.435'),('.55','.535','.38'),('3.4','.1','.098')]
    rng=Random(7125649)
    worst=F(2)
    total=0
    for d,h,M in [tuple(map(F,row)) for row in params]:
        need(h<=F('.65') and h*M<F('.282') and
             (1+d-h)**2>=d*(1+d),'E1')
        for run in range(300):
            E=S=gap=ZERO
            k=n=0
            for i in range(rng.randint(2,21)):
                j=rng.choice([1,1,1,2,2,3,5,7])
                u=F(rng.randint(1,150),rng.randint(1,29))
                if i==0 or not rng.randrange(5):
                    n+=1
                    gap=ZERO
                ys=[F(a,50) for a in sorted(rng.sample(range(1,50),rng.randrange(5)))]
                credit=ZERO
                for l,y in zip([ZERO]+ys,ys):
                    credit+=(y-l)*h*min(M,1-y)
                q=ONE-(h*min(M,1-ys[0]) if ys else ZERO)
                E+=((1+d/j)/2-credit)*u**2+q*u*gap
                S+=u
                gap=(1-ys[-1])*u if ys else gap+u
                n+=len(ys)
                k+=j
            for t in prices:
                ratio=E*(t*k+n)/(S**2*local_price(d,h,M,t))
                need(ratio>=ONE,'aggregate price lower bound')
                worst=min(worst,ratio)
                total+=1
    print('PASS arrays x prices',total,'minimum ratio >=',int(worst*10**6),'/ 1000000')


if __name__=='__main__':
    runs=[auction(j) for j in range(54)]
    print('PASS reserve events, adverse ties, exact projection')
    print('auctions',len(runs),'edges, reserves, tied bids',*map(sum,zip(*runs)))
    arrays()
