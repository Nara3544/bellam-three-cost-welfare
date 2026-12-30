"""Exact ordered projection (Q6), and exact linear minimization (Q7).
The vertex checker only needs the ordered simplex intersected with a band."""
from fractions import Fraction as F
from random import Random

rr=(F('0.0665'),F('0.0695'))
aa=(F('0.568'),F('0.575'))
def widths(m):return F(1,5*m),F(4,5*m)
def clip(x,b):return max(b[0],min(x,b[1]))

def average(u):
    blocks=[]
    for t in u:
        blocks.append((t,1))
        while len(blocks)>1:
            w,p=blocks[-2]
            z,q=blocks[-1]
            if w*q<=z*p:break
            blocks[-2:]=[(w+z,p+q)]
    return [(w/p,p) for w,p in blocks]

def project(u):
    """Piecewise linear sweep. Do not sum per-entry rational block means."""
    c=sum(u)
    m=len(u)-1
    l,h=widths(m)
    blocks=average(u[1:])
    # The input to a sum sweep is a list of pairs (mean, multiplicity).
    slopes={}
    for w,p in blocks:
        slopes[w-h]=slopes.get(w-h,0)-p
        slopes[w-l]=slopes.get(w-l,0)+p
    offsets={}
    def at_level(L):
        if L in offsets:return offsets[L]
        b,d=m*h,0
        for t,e in sorted(slopes.items()):
            if b+d*t<=L:
                assert d<0
                offsets[L]=(L-b)/d
                return offsets[L]
            b,d=b-e*t,d+e
        raise ArithmeticError("level")
    t1,t2=at_level(aa[1]),at_level(aa[0])
    assert t1<t2
    # Changes of slope for [S]_A, discarding portions outside [t1,t2].
    updates={t:v for t,v in slopes.items() if t1<t<t2}
    updates[t1]=sum(v for t,v in slopes.items() if t<=t1)
    updates[t2]=-sum(v for t,v in slopes.items() if t<t2)
    for t,e in ((u[0]-rr[1],-1),(u[0]-rr[0],1)):
        updates[t]=updates.get(t,0)+e
    b,d=rr[1]+aa[1]-c,-1
    for t,e in sorted(updates.items()):
        if b+d*t<=0:break
        b,d=b-e*t,d+e
    t=-b/d
    y=clip(t,(t1,t2))
    x=[clip(u[0]-t,rr)]+[clip(w-y,(l,h)) for w,p in blocks for j in range(p)]
    assert sum(x)-c==t
    return x

def objective(g,slow=False):
    m=len(g)-1
    l,h=widths(m)
    b=l*sum(g[1:])
    a=m*l
    points=[(a,b)]
    for v in g[:0:-1]:
        b+=v*(h-l)
        a+=h-l
        points.append((a,b))
    def segment(p,q):
        a,b=p
        c,d=q
        if c>=aa[0] and a<=aa[1]:
            x=max(a,aa[0]) if d>=b else min(c,aa[1])
            return b+(d-b)*(x-a)/(c-a)
        return None
    if slow:
        edges=((p,q) for i,p in enumerate(points) for q in points[i+1:])
    else:
        hull=[]
        for x,y in points:
            while len(hull)>=2:
                (a,b),(c,d)=hull[-2:]
                if (d-b)*(x-c)<(y-d)*(c-a):break
                hull.pop()
            hull.append((x,y))
        edges=zip(hull,hull[1:])
    return min(g[0]*r for r in rr)+min(v for v in
                    (segment(p,q) for p,q in edges) if v is not None)

def certify(x,u,slow):
    assert rr[0]<=x[0]<=rr[1]
    l,h=widths(len(x)-1)
    assert l<=x[1]<=x[-1]<=h and x[1:]==sorted(x[1:])
    assert aa[0]<=sum(x[1:])<=aa[1]
    t=sum(x)-sum(u)
    g=[y-z+t for y,z in zip(x,u)]
    value=sum(a*b for a,b in zip(x,g))
    assert objective(g)==value
    if slow:assert objective(g,True)==value

def run():
    rng=Random(881112)
    n=0
    for m in list(range(1,22))+[2048]:
        for j in range(20 if m<100 else 5):
            u=[F(rng.randint(10,30),300)]+[F(rng.randrange(-2,14),10*m) for i in range(m)]
            if j==0:u[1:]=[F(572,1000*m)]*m
            if j in (1,2):u[1:]=sorted(u[1:],reverse=(j==2))
            if j==3:u=[F(68,1000)]+[F(rng.randrange(555,590),1000*m) for i in range(m)]
            if j==4:u=[rr[0]]+[aa[1]/m]*m
            if j in (5,6,7):u[1:]=[F(rng.randint(0,1),m) for i in range(m)]
            x=project(u)
            certify(x,u,m<100)
            if m<100:
                g=[F(rng.randrange(-50,51),256) for i in range(m+1)]
                assert objective(g)==objective(g,True)
            n+=1
    print("PASS",n,"ordered projections with exact KKT conditions, 420 exhaustive chord checks on random linear objectives")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    run()
