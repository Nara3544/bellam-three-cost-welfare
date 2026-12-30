"""Reconstruct both marginals of the unique worst pair, k=13.
The only numerical proposal is a millionth-resolution interior seed.
All certificates and the full price tree use signed integer intervals.
"""
from pathlib import Path
import csv,sys
from fractions import Fraction as F
from small.refine import B,S,U,Z,certify

m=12
seed=[80936,26616,31741,36274,40056,43142,45672,47786,49602,51208,52671,54045,55374,4334848]
digits=48
ten=10**digits
def fmt(l):
    assert l>=0
    t=str(l).rjust(digits+1,'0')
    return t[:-digits]+'.'+t[-digits:]
def dec(x):
    l=x.l*ten//S;h=-((-x.h*ten)//S)
    assert 0<=l<=h<=l+2
    return [fmt(l),fmt(h)]
def zero(v):assert v.l<=0<=v.h
def positive(x):return B(max(0,x.l),max(0,x.h))
def table(dir,name,rows):
    with (dir/(name+'.csv')).open('w',newline='') as fp:
        csv.writer(fp,lineterminator='\n').writerows(rows)
def covers(lower,upper,x):
    assert F(lower)<=F(x.l,S)<=F(x.h,S)<=F(upper)
def calculate(dir,vals):
    assert len(vals)==m+3
    r=vals[0];a=[Z]+vals[1:m+1];K,gamma=vals[-2:]
    with Path('values.csv').open() as fp:
        t=next(row for row in csv.DictReader(fp) if row['k']=='13')
    for l,v in [('K',K),('gamma',gamma)]:covers(t[l+'_lower'],t[l+'_upper'],v)
    labels=['r']+['a'+str(j) for j in range(1,m+1)]+['K','gamma']
    table(dir,'coordinates',[['coordinate','lower','upper']]+[[lab,*dec(v)] for lab,v in zip(labels,vals)])
    x=U/(U+r);s=U-x
    P=[U]
    for u in a[1:]:P.append(P[-1]*(U-u))
    C=[Z]+[U-x*p for p in P[1:]]
    mass=[P[-1]]+[P[-1]/P[i]*a[i] for i in range(1,m+1)]
    assert 0<s.l<=s.h<C[1].l and C[-1].h<S and all(v.l>0 for v in mass)
    zero(sum(mass,Z)-U)
    seller=[['rank','cost_lower','cost_upper','probability_lower','probability_upper']]
    for i,(c,w) in enumerate(zip(C,mass)):
        if i:
            assert C[i-1].h<c.l
            zero(sum(mass[:i+1],Z)*(U-c)-P[-1]*x)
        seller.append([i,*dec(c),*dec(w)])
    table(dir,'seller',seller)
    M=sum((v*w for v,w in zip(C,mass)),Z)
    def gain(t):
        return sum((w*positive(t-v) for v,w in zip(C,mass)),Z)
    # A root child is exactly s or c_{i-1}; a nonroot child is strictly
    # inside its corresponding cost interval.  Keep the highest eligible rank.
    nodes=[]
    def add(key,parent,i,depth,t,w,top):
        assert w.l>0
        nodes.append((key,parent,i,depth,t,w))
        for j in range(1,top+1):
            assert t.l>C[j].h
            edge=mass[j]*(t-C[j])
            end=C[j]-edge/sum(mass[:j],Z)
            if depth==0:
                u=s if j==1 else C[j-1]
                zero(u-end)
                last=max(0,j-2)
            else:
                u=end
                assert (s if j==1 else C[j-1]).h<u.l<=u.h<C[j].l
                last=j-1
            g=gain(u)
            assert g.l>0
            new=w*edge/g
            zero(new*g-w*edge)
            add(key+'.'+str(j),key,j,depth+1,u,new,last)
    add('root','',0,0,U,U,m)
    assert len(nodes)==1+2**(m-1)
    nodes.sort(key=lambda v:v[-2].l)
    total=sum((v[-1] for v in nodes),Z)
    prob={k:w/total for k,_,_,_,t,w in nodes}
    zero(sum(prob.values(),Z)-U)
    buyer=[['id','parent','rank','depth','value_lower','value_upper','probability_lower','probability_upper']]
    bykey={key:t for key,_,_,_,t,_ in nodes}
    D=M;loss=Z;minimum=S;w_min=S
    for k,(key,parent,i,depth,t,w) in enumerate(nodes):
        if k:
            delta=t.l-nodes[k-1][-2].h
            assert delta>0
            minimum=min(minimum,delta)
            assert F(dec(t)[0])>F(dec(nodes[k-1][-2])[1])
        v=prob[key]
        assert v.l>0 and F(dec(v)[0])>0
        w_min=min(w_min,v.l)
        D=D+v*gain(t)
        if parent:
            z=prob[parent]*mass[i]*(bykey[parent]-C[i])
            zero(z-v*gain(t))
            loss=loss+z
        buyer.append([key,parent,i,depth,*dec(t),*dec(v)])
    g=U-loss/D
    zero(g-gamma)
    # Re-evaluate the loss at reserve zero without using the edge weights.
    lost=sum((prob[key]*(gain(t)-mass[0]*t) for key,t in bykey.items()),Z)
    zero(lost-loss)
    assert (g.h-g.l)*10**45<S
    table(dir,'buyer',buyer)
    print('PASS unique k=13 odds and guarantee lie in values.csv')
    print('PASS seller atoms',len(mass),'buyer atoms',len(nodes),'maximum depth',max(v[3] for v in nodes))
    print('PASS minimum separation at least',fmt(minimum*ten//S))
    print('PASS minimum buyer mass at least',fmt(w_min*ten//S))
    print('PASS high value 1, probability',*dec(prob['root']))
    print('PASS welfare ratio by mass balance and loss at zero',*dec(g))
    print('PASS welfare ratio by stationary equations',*dec(gamma))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('pair13')
    dest.mkdir(exist_ok=True,parents=True)
    calculate(dest,certify(seed))
