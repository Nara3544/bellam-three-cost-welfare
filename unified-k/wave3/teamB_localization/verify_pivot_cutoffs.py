"""Exact check of the compensated pivot at all active parent cutoffs."""
from verify_redistribution import Q, combinations, bid


def cutoffs(c,f,v):
    H=[sum(f[:i+1]) for i in range(len(f))]
    points={Q(0),v,*(x for x in c if x<v)}
    for i,l in combinations(range(len(c)),2):
        r=v-(v-c[l])*H[l]/H[i]
        if c[i]<=r<=c[i+1] and r<v:
            points.add(r)
    points=sorted(points)
    result=[Q(0)]*len(c)
    for left,right in zip(points,points[1:]):
        price=bid(f,c,v,(left+right)/2)
        for i,x in enumerate(c):
            if price<x<v:
                result[i]=right
    return result


def check(c,f,j):
    F=sum(f[:j+1])
    V=min((sum(f[:i+1])*c[i]-F*c[j])/sum(f[j+1:i+1])
          for i in range(j+1,len(c)))
    d=c[j+1]
    values={Q(i,12) for i in range(1,16)}|set(c)|{V,(V+d)/2}
    baseline={v:cutoffs(c,f,v) for v in values}
    counts=[0]*4
    for u in (d,(V+d)/2,V):
        eps=min(F,f[j+1])/64
        chosen={v for v in values if v<=u or v>V}
        while True:
            b=c[j]+eps*(u-c[j])/(F+eps)
            if b<d and all(v>b for v in chosen if v>c[j]):
                ok=True
                for v in chosen:
                    other=max((v-c[i])*sum(f[:i+1]) for i in range(j+1,len(c)))
                    moved=(F+eps)*(v-b)
                    if (d<v<u and moved<=other) or (v>V and moved>=other):
                        ok=False
                if ok:break
            eps/=2
        h,g=list(c),list(f)
        h[j]=b
        g[j]+=eps
        g[j+1]-=eps
        for v in chosen:
            if v<=c[j]:continue
            new=cutoffs(h,g,v)
            for i,x in enumerate(c):
                if i==0 or x>=v:continue
                assert new[i]>=baseline[v][i],(c,f,j,v,i,u)
                counts[0]+=1
                counts[1]+=int(v==V)
                counts[2]+=int(baseline[v][i]==c[j])
                counts[3]+=int(new[i]>baseline[v][i])
    return counts


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    total=[0]*4
    for n in range(3,6):
        for row in combinations(range(1,6),n-1):
            c=[Q(0)]+[Q(i,6) for i in row]
            for ws in ([1]*n,list(range(1,n+1)),[10,1]+[3]*(n-2)):
                f=[Q(i,sum(ws)) for i in ws]
                for j in range(1,n-1):
                    total=[x+y for x,y in zip(total,check(c,f,j))]
    assert all(total)
    print('PASS',*total)
