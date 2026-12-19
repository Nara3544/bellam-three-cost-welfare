"""Exact reserve-cell test for compensated exposure, including pivot ties."""
from verify_redistribution import Q, combinations, bid, dot, missed


def check(c, f, j, u, lam):
    b, d = c[j:j+2]
    F = sum(f[:j+1])
    B = F-f[j]
    a = f[j]/F
    eps = min(f[j+1]/4, F/128)
    eta = eps*(u-b)/(F+eps)
    h, g = list(c), list(f)
    h[j] += eta
    g[j] += eps
    g[j+1] -= eps
    drop = B*eta-eps*(u-d)
    if drop <= 0 or h[j]>=d:
        return (0,0,0)
    assert dot(f,c)-dot(g,h)==drop
    n=above=compensated=0
    V=min((sum(f[:l+1])*c[l]-F*b)/sum(f[j+1:l+1]) for l in range(j+1,len(c)))
    assert u<=V
    for v in {Q(i,12) for i in range(16)} | {u,V,*c}:
        if b<v<=h[j]:
            continue
        if v>u and max((v-c[l])*sum(f[:l+1]) for l in range(j+1,len(c))) <= (v-h[j])*(F+eps):
            continue
        if d<v<u and max((v-c[l])*sum(f[:l+1]) for l in range(j+1,len(c))) >= (v-h[j])*(F+eps):
            continue
        change=dot(f,[max(v,x) for x in c])-dot(g,[max(v,x) for x in h])
        if v<=b:
            floor=lam*drop
        elif v<=d:
            floor=lam*eps*(d-v)+min(0,B*eta+eps*(v-u))
        elif v<=u:
            floor=-eps*(v-d)
        else:
            floor=0
        cuts={Q(0),v,*c,*h}
        for prices,mass in ((c,f),(h,g)):
            H=[sum(mass[:i+1]) for i in range(len(c))]
            for i,l in combinations(range(len(c)),2):
                r=v-(v-prices[l])*H[l]/H[i]
                if prices[i]<=r<=prices[i+1]:cuts.add(r)
        points=sorted(cuts)
        cuts.update((x+y)/2 for x,y in zip(points,points[1:]))
        for r in cuts:
            old=dot(f,missed(c,v,bid(f,c,v,r)))
            new=dot(g,missed(h,v,bid(g,h,v,r)))
            assert new-old+lam*change>=floor,(c,f,j,u,v,r)
            n+=1
            above+=int(d<v<=u)
            compensated+=int(new<old and floor>=0)
    return n,above,compensated


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    total=[0,0,0]
    for n in range(3,6):
        for row in combinations(range(1,6),n-1):
            c=[Q(0)]+[Q(i,6) for i in row]
            for weights in ([1]*n,[10]+[1]*(n-1),[5]+[1]*(n-1),[10,1]+[3]*(n-2)):
                f=[Q(w,sum(weights)) for w in weights]
                for j in range(1,n-1):
                    d=c[j+1]
                    F=sum(f[:j+1])
                    V=min((sum(f[:l+1])*c[l]-F*c[j])/sum(f[j+1:l+1]) for l in range(j+1,len(c)))
                    for u in sorted({d,min(V,d+(d-c[j])/2),V}):
                        counts=check(c,f,j,u,Q(1,5))
                        total=[a+b for a,b in zip(total,counts)]
    assert all(total)
    print('PASS',*total)
