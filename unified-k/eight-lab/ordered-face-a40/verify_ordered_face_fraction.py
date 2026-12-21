"""Independent exact-rational replay for the first-rank insertion floor."""
from fractions import Fraction as Q
from functools import lru_cache

K = Q(204903, 45097)
DELTA = Q(231, 50) - K

@lru_cache(None)
def gain_upper(a,r,m):
    pts=[a*j/8 for j in range(9)]
    val=[x*x/(r+x) for x in pts]
    I=a*(val[0]+2*sum(val[1:-1])+val[-1])/16
    return min(a+Q(m-1,4*m)*a*a,a+Q(m-1,2*m)*I)

@lru_cache(None)
def root_lower(a,b,s,m):
    I=a*sum(1/(s+a*Q(2*j+1,16)) for j in range(8))/8
    return I+a*a/(2*m*(s+b)**2)

def audit(w_cap=40):
    assert DELTA>0 and w_cap>=7
    stats=[0,0,0,0,0]
    todo=[(((Q(177,512),Q(403,512)),(Q(19,1000),Q(15,64)),(Q(0),Q(1,w_cap))),0)]
    while todo:
        B,depth=todo.pop()
        stats[4]=max(stats[4],depth)
        (al,ah),(rl,rh),(wl,wh)=B
        ul,uh=al*wl,ah*wh
        P7=1/((1-al*wh)*(1-al*(1-wh)/6)**6)
        d7=(1+rl)*(P7-1)-ah
        if min(d7-K*rl,(1+rh)*(P7-1)-ah-K*rh)>=0:
            stats[0]+=1; continue
        g7=gain_upper(ah,rl,7)
        h7=root_lower(al,ah,rh,7)+max(0,g7-ah)/(rh+ah)
        if (1+rl)*P7+max(0,d7)*h7-K*g7>=0:
            stats[1]+=1; continue

        pl,ph=al*(1-wh),ah*(1-wl)
        Rl,Rh=rl+ul,rh+uh
        P=(1-pl/6)**-6
        d=max(0,(1+Rl)*(P-1)-ph)
        g=gain_upper(ph,Rl,6)
        h=root_lower(pl,ph,Rh,6)
        C0=(1+Rl)*P
        def endpoint(H,base):
            e=max(0,ph-Rl*H)
            slope=max(0,(K-d/Rh)*(1+e)-Rl*P*(1+H))
            curv=Rl*P*(1+H)+P+d/Rh**2
            return base-uh*slope+ul**2*curv

        flow=C0+d*(h+max(0,g-ph)/(Rh+ph))-K*g
        if endpoint(h,max(DELTA*pl,flow))>0:
            stats[2]+=1;continue
        if all(endpoint(H,max(DELTA*gl,C0+d*H-K*gh))>0
               for j in range(16)
               for gl,gh in [(pl+(g-pl)*j/16,pl+(g-pl)*(j+1)/16)]
               for H in [h+max(0,gl-ph)/(Rh+ph)]):
            stats[2]+=1;continue
        if depth>=65 or stats[3]>=100000:
            raise RuntimeError(('unresolved', B, depth, stats))
        j=max(range(3),key=lambda j:(B[j][1]-B[j][0])*(1,2,8)[j])
        a,b=B[j]; mid=(a+b)/2
        L=list(B); R=list(B); L[j]=(a,mid); R[j]=(mid,b)
        todo.extend(((R,depth+1),(L,depth+1)))
        stats[3]+=1
    assert sum(stats[:3])==stats[3]+1
    assert stats == [3, 944, 4312, 5258, 26], stats
    print('PASS exact rational independent cover',stats,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    audit()
