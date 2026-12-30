"""High precision certified slopes for the four ranks, using LIMIT only."""
from limit import endpoints,Profile,display,req,ONE,ZERO,I,expand

def integrate(p,a,b,panels,n):
    req(n>=2 and not n%2 and a.hi<b.lo,'quadrature setup')
    h=(b-a)/(2*panels)
    req(h.lo>0,'half width')
    # Compute h**j without rounding the power to the fixed dyadic scale.
    ans=ZERO
    for i in range(panels):
        c=a+(2*i+1)*h
        co=p.density(c,n-1)
        mag=p.density(I(c.lo-h.hi,c.hi+h.hi),n)[n].mag()
        val=ZERO
        for j in range(0,n,2):
            lo,hi=h.lo**(j+1),h.hi**(j+1)
            d=ONE**(j+1)*(j+1)
            u=co[j].lo;v=co[j].hi
            val+=I(min(lo*u,hi*u)//d,-((-max(lo*v,hi*v))//d))
        tail=-((-mag*h.hi**(n+1))//(ONE**(n+1)*(n+1)))
        ans+=2*expand(val,tail)
    return ans

def locations():
    p=Profile(endpoints())
    pts=p.locations()
    grid=[p.r]+pts+[p.Q]
    panels=[4,30,144,2,92]
    pieces=[integrate(p,a,b,n,34) for a,b,n in zip(grid,grid[1:],panels)]
    total=sum(pieces,ZERO)
    res=[sum(pieces[:j+1],ZERO)/total for j in range(4)]
    print('Z',display(total,50))
    for name,t in zip(('hazard','early','late','peak'),res):
        print(name,display(t,50),flush=True)
        req((t.hi-t.lo)*10**44<ONE,'slope enclosure')
    return res
if __name__=='__main__':
    locations()
    print('PASS high precision inclinations')
