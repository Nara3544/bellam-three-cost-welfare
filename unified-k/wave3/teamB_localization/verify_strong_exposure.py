"""Pointwise regression of the two-atom motion over all reserve cells."""
from verify_redistribution import Q, combinations, bid, dot, missed


def check(c,f,j,u):
    F=sum(f[:j+1])
    d=c[j+1]
    eta=(u-c[j])/128
    eps=F*eta/(u-c[j]-eta)
    h,g=list(c),list(f)
    h[j]+=eta
    g[j]+=eps
    g[j+1]-=eps
    assert g[j+1]>0
    count=0
    for v in {Q(i,12) for i in range(16)} | {u,*c}:
        if v>c[j]:
            if v<=d:
                if v>u or v<=h[j] or g[j]*(v-h[j])<f[j]*(v-c[j]):continue
            elif max((v-c[i])*sum(f[:i+1]) for i in range(j+1,len(c)))<=(v-h[j])*(F+eps):
                continue
        assert dot(g,[max(v,x) for x in h])<=dot(f,[max(v,x) for x in c])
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
            assert new>=old,(c,f,j,u,v,r)
            count+=1
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    total=0
    for n in range(3,6):
        for row in combinations(range(1,6),n-1):
            c=[Q(0)]+[Q(i,6) for i in row]
            for weights in ([1]*n,list(range(1,n+1)),list(range(n,0,-1))):
                f=[Q(w,sum(weights)) for w in weights]
                for j in range(1,n-1):
                    for u in (c[j+1],(c[j]+c[j+1])/2):
                        total+=check(c,f,j,u)
    print('PASS',total)
