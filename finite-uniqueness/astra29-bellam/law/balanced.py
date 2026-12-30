"""For each k=13 support grid chosen by caps.py certify the exact grid optimum.
All operations are integer, with 48, 60 or 72 fractional digits."""
from caps import proof,data,num,fmt,B,ceil,SHIFT
from pathlib import Path
import csv,argparse,bisect
scale=10**72
P=10**60

def inputs():
    costs=data('seller.csv');rows=data('buyer.csv')
    A=[num(x['cost_lower']) for x in costs];Z=[num(x['cost_upper']) for x in costs]
    p=[num(x['probability_lower']) for x in costs];s=[num(x['probability_upper']) for x in costs]
    # Positive probabilities may be chosen independently in their intervals;
    # the atom at zero gets all the remaining probability.
    p[0]=B-sum(s[1:]);s[0]=B-sum(p[1:])
    assert A[0]==Z[0]==0 and 0<p[0]<=s[0]<B and min(p)>0
    assert all(lo<=hi and hi<nxt for lo,hi,nxt in zip(A,Z,A[1:]))
    M=sum(v*w for v,w in zip(A,p));U=sum(v*w for v,w in zip(Z,s))
    assert all(x<p[0] for x in s[1:])
    index={x['id']:j for j,x in enumerate(rows)}
    values=[num(x['value_lower'])-SHIFT for x in rows]
    assert 0<values[0]<Z[1]<values[-1]<B
    assert all(x<y for x,y in zip(values,values[1:]))
    # t_i(max value)>c_{i-1} implies strict profit ordering for every lower value.
    for i in range(1,len(p)):
        assert (A[i]-Z[i-1])*sum(p[:i])>s[i]*(values[-1]-A[i])
    low=[];high=[];edges=[]
    for j,(x,y) in enumerate(zip(rows,values)):
        assert all(y>hi or y<lo for lo,hi in zip(A,Z))
        low.append(sum(w*max(0,y-z) for z,w in zip(Z,p)))
        high.append(sum(w*max(0,y-z) for z,w in zip(A,s)))
        out=[]
        for i in range(1,len(p)):
            if y< A[i]:continue
            u=index[x['id']+'.'+str(i)]
            # Direct price comparison in the entire rectangular enclosure.
            assert 0<=u<j
            assert (A[i]-values[u])*sum(p[:i])>s[i]*(y-A[i])
            assert (Z[i]-values[u+1])*sum(s[:i])<p[i]*(y-Z[i])
            out.append((u,p[i]*(y-Z[i]),s[i]*(y-A[i])))
        edges.append(out)
    assert sum(map(len,edges))==len(rows)-1
    g=num(data('coordinates.csv')[-1]['lower'])
    return M,U,low,high,edges,values,g

def grid(v,data,store):
    M,U,e,f,edges,values,g=data;n=len(v)
    assert v[0]==0
    if n==1:return [n,fmt(B),fmt(B),fmt(B),fmt(B-g)],[(1,fmt(values[v[0]]),fmt(B),fmt(B),'1.'+'0'*60)],scale
    assert v[-1]==len(e)-1
    # Each edge debits its receiver at the last selected grid point
    # strictly below the cutoff. x,X enclose the unnormalised probabilities.
    E=[e[i] for i in v];F=[f[i] for i in v]
    x=[0]*n;X=[0]*n;x[-1]=X[-1]=scale
    links=[[(bisect.bisect_right(v,u)-1,l,h) for u,l,h in edges[i]] for i in v]
    for j in range(n-1,-1,-1):
        assert 0<x[j]<=X[j]
        for i,l,h in links[j]:
            assert 0<=i<j and 0<l<=h
            x[i]+=x[j]*l//F[i];X[i]+=ceil(X[j]*h,E[i])
    total=sum(x);wide=sum(X)
    loss=sum(y*w for y,w in zip(x[:-1],E))
    cap=sum(y*w for y,w in zip(X[:-1],F))
    kl=(M*total+scale*E[-1])*scale//cap
    kh=ceil((U*wide+scale*F[-1])*scale,loss)
    lo=kl*B//(kl+scale);hi=ceil(kh*B,kh+scale)
    assert lo<=hi<B and hi>=g and hi-lo<1000000
    # Dual: strictly increasing scores give a full set of binding reserve rows.
    L=[];H=[];prev=0;gap=scale
    for j in range(n):
        l=kl-ceil(U*scale,E[j]);h=kh-M*scale//F[j]
        for i,a,b in links[j]:
            l+=a*L[i]//F[j];h+=ceil(b*H[i],E[j])
        assert prev<l<=h,(n,j,l-prev)
        gap=min(gap,l-prev);prev=h
        L.append(l);H.append(h)
    assert L[-1]<=kh+scale and H[-1]>=kl+scale
    # Concrete rational probabilities and an independent bound for every reserve row.
    weights=[P*y//wide for y in x]
    weights[0]+=P-sum(weights)
    assert min(weights)>0 and sum(weights)==P
    out=[0]*n;D=P*U
    for j,w in enumerate(weights):
        D+=w*F[j]
        for i,a,b in links[j]:out[i]+=w*a
    current=sum(out);Lstar=current
    for j in range(n-1):
        current+=weights[j]*E[j]-out[j]
        Lstar=min(Lstar,current)
    real=B-Lstar*B//D
    assert real>=lo and real-hi<1000000,(n,real-hi)
    info=None
    if store:info=[(i+1,fmt(values[i]),fmt(l*B//wide),fmt(ceil(h*B,total)),str(w//P)+'.'+str(w%P).zfill(60))
                         for i,l,h,w in zip(v,x,X,weights)]
    return [n,fmt(max(lo,g)),fmt(hi),fmt(real),fmt(real-g)],info,gap

def save(path,header,rows):
    with path.open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(header);w.writerows(rows)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('out',type=Path)
    parser.add_argument('--n',type=int,nargs='+',default=[1,13,64,256,2049])
    x=parser.parse_args();x.out.mkdir(parents=True,exist_ok=True)
    res,_,sel=proof();original=inputs()
    assert all(1<=n<=len(res) for n in x.n)
    costs=data('seller.csv')
    probs=[num(j['probability_lower']) for j in costs];probs[0]=B-sum(probs[1:])
    save(x.out/'seller.csv',['cost','probability'],[(row['cost_lower'],fmt(z)) for row,z in zip(costs,probs)])
    bounds=[];gap=scale;width=0
    for n in range(1,len(res)+1):
        row,info,step=grid(sel(n),original,n in x.n)
        gap=min(gap,step);width=max(width,num(row[2])-num(row[1]),num(row[3])-num(row[1]))
        bounds.append(row)
        if info and n in x.n:
            save(x.out/('buyer_'+str(n)+'.csv'),['buyer_row','value','probability_lower','probability_upper','concrete_probability'],info)
        if n in (1,2,8,13,32,64,128,256,512,1024,2048,2049):print('PASS n',n,'excess <=',row[-1],flush=True)
    save(x.out/'bounds.csv',['n','grid_min_lower','grid_min_upper','concrete_upper','excess_upper'],bounds)
    print('PASS all grids',len(bounds),'certified steps',sum(range(2,len(bounds)+1)),'min step in 1e-72 units',gap)
    print('PASS max grid or concrete uncertainty in 1e-48 units',width)
