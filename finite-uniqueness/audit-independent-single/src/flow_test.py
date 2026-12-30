"""Independent numerical check of Flow on supplied meshes. Not a proof by truncation.
Use polynomials for the rows and backward raw moments for the suffix measure.
"""
from decimal import Decimal as D, localcontext
from math import comb
import check

def sample(m,r,A,K,amp,L):
    r,A,K,amp=map(D,(r,A,K,amp))
    widths=[(A-amp+2*amp*j/(m-1))/m for j in range(m)]
    C=1+r
    q=[r]
    for u in widths:
        C/=1-u
        q.append(q[-1]+u)
    Q=q[-1];d=C-1-Q
    def hc(q):
        def ei(x):
            w=-x;s=w
            for j in range(2,50):
                w*=-x/j
                s+=w/j
            return x.ln()+s
        return q.exp()*(1+Q)*(ei(Q)-ei(q))-1+(q-Q).exp()
    ex=(C/(1+r)).ln()-A
    xi=[D(0)]
    moments=[D(0)]*(L+1)
    G=D(0)
    for i in range(m-1,-1,-1):
        a=widths[i]
        G+=a*(1+moments[1])
        t=a/q[i+1]
        main=[D(1)];shrink=[D(1)]
        for j in range(L):
            main.append(main[-1]*a)
            shrink.append(shrink[-1]*(1-a))
        tel=[D(0)]*(L+1)
        for j in range(L-1,-1,-1):
            tel[j]=t*(moments[j+1]+tel[j+1])
        new=[]
        for j in range(L+1):
            old=sum(comb(j,k)*main[j-k]*shrink[k]*moments[k] for k in range(j+1))
            extra=main[j]*sum(comb(j,k)*(-1)**k*tel[k] for k in range(j+1))
            new.append(old+extra)
        moments=new;moments[0]+=a/q[i]
        xi.append(moments[0]-hc(q[i]))
    xi.reverse()
    G0=(r-1)*hc(r)+(1+Q)*(Q/r).ln()-A
    row=[-d]+[D(0)]*L
    nodes=[]
    for i in range(m+1):
        U=q[i]*row[1]-row[0]
        Rc=K*(q[i]-1)+(d+K*(1-r))*(r-q[i]).exp()
        D0=-2*row[2]
        D1=-sum(j*(j-1)*row[j] for j in range(2,L+1))
        nodes.append((m*xi[i],m*D0,m*D1,m*(U-Rc)))
        if i==m:break
        a=widths[i]
        # translate the Taylor polynomial to a, then evaluate each branch
        powers=[D(1)]
        for j in range(L):
            powers.append(powers[-1]*a)
        shift=[sum(comb(k,j)*powers[k-j]*row[k] for k in range(j,L+1)) for j in range(L+1)]
        den=q[i+1]
        R=shift[0]/den
        row=[shift[0],shift[1]*(1-a)+a*(K+R)]
        for j in range(1,L):
            R=((-1)**j*powers[j]*shift[j]+a*R)/den
            row.append(shift[j+1]*(1-a)**(j+1)+a*R)
    return (m*ex,m*xi[0],m*(G0-G),nodes[-2][3],nodes[-2][1]),nodes

def main():
    assert __debug__
    cases=[(193,9/128,73/128,65/16,0),(237,9/128,73/128,65/16,21/128),
           (513,5/64,9/16,17/4,15/128)]
    results=check.batches(cases)
    def contains(v,x):
        a,b=map(float,v)
        assert a-1e-11<=float(x)<=b+1e-11,(a,b,x)
    count=0
    for args in cases:
        with localcontext() as ctx:
            ctx.prec=50
            z,data=sample(*args,18)
            y,other=sample(*args,22)
            assert all(abs(a-b)<D('1e-15') for x,w in zip([z]+data,[y]+other) for a,b in zip(x,w))
            out=next(results)
            for x,k in zip(z,out):
                contains(k,x)
            for xi,d0,d1,rc in data:
                v=next(results)
                contains(v[0],xi)
                contains(v[1],d0)
                contains(v[1],d1)
                contains(v[2],rc)
                count+=1
    assert next(results,None) is None
    print("PASS numerical moment and row checks",count,"nodes at orders 18 and 22, meshes 193 237 513")

if __name__=="__main__":
    main()
