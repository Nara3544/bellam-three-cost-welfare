"""Independent finite checks for the estimates of UNIFORM-BUYER, SUPPORT and JOINT.
The all-size arguments are in the documents. All assertions here use rationals.
"""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from math import comb
from pathlib import Path

def need(a,msg):
    if not a:raise ArithmeticError(msg)

def expo(t,n=32):
    acc=p=F(1)
    for j in range(1,n+1):
        p=p*t/j
        acc+=p
    return acc,acc+p*t/(n+1)/(1-t/(n+2))

def constants():
    # Numerical margins in the cone and slope checks are intentionally loose.
    path=Path(__file__).resolve().parent.parent/'results'
    lines=(path/'cone.log').read_text().splitlines()
    need(len(lines)==7,'prefix bands')
    for line in lines:
        need(line.startswith('PASS') and F(line.split('R>=')[1].split()[0])>F('.13'),'R margin')
    lines=(path/'adverse.log').read_text().splitlines()
    need(len(lines)==2,'adverse cases')
    for line in lines:
        a,b=line.split('U_m\'(1)-1 ')[1].split()[0].rstrip(','),line.split('sigma*(1-P_m) ')[1].split()[0]
        need(F(a)>F('.0291') and F(b)<F('.819'),'adverse margin')
    f0=F('.47')
    price=f0/F('1.18')
    need(price>F('.39') and F('.04')*price>F(1,64),'price')
    need(F('.022')*price>F(1,128),'activation')
    need(F('.04')/F('1.75')/F('5.55')>F(1,256),'N(s)')
    need(F('.029')/F('5.55')>F(1,256),'sales slack')
    need(F('.022')*4/8/F('.75')**2/6>F(1,512),'density')
    need(128*257*F(3,2)<2**16,'test function')
    need(128*1280+(2**16)*2048+256<2**28,'transport')
    need(F('1.6')/F('.77')<3 and F('.13')*price>F(1,32),'geometry')
    print('PASS uniform margins and constants')

    # Independently check J2 from the coarse rectangle proved in limit/other.py.
    need(expo(F('.570'))[1]<F('.936')/F('.529'),'log lower')
    need(expo(F('.580'))[0]>F('.937')/F('.527'),'log upper')
    need(F('.527')*F('.063')/F('.937')>F('.035'),'pa lower')
    need(F('.529')*F('.064')/F('.936')<F('.037'),'pa upper')
    need(F('.471')-F('.037')-F('.529')*F('.58')>F('.12'),'M lower')
    need(F('.473')-F('.035')-F('.527')*F('.57')<F('.138'),'M upper')
    need(F('.199')*F('.138')<F('.801')*F('.035'),'ell<a')
    need((F('.802')-F('.198')*F('.12')/F('.037'))/2<F('.198'),'high slack')
    need(F('.937')*F('.58')<F('.65'),'low first moment')
    need(F('.85')>F('1.03')*F('.802'),'outliers')
    print('PASS J2 constants, from the coarse parameter box')

def tree(m):
    # A rational staircase with nonconstant hazards; an algebra check, not an optimum.
    r=F(7,100)
    a=[F(0)]+[F(4*m+2*i,10*m*m) for i in range(1,m+1)]
    P=[F(1)]
    for t in a[1:]:P.append(P[-1]*(1-t))
    c=[F(0)]+[1-t/(1+r) for t in P[1:]]
    f=[P[-1]]+[P[-1]*a[i]/P[i] for i in range(1,m+1)]
    need(sum(f)==1 and sum(c0*f0 for c0,f0 in zip(c,f))>0,'seller')
    def E(x):return sum(b*max(x-t,F(0)) for t,b in zip(c,f))
    nodes=[((),F(1),F(1))]
    for idx,x,w in nodes:
        for i in range(1,m+1):
            if c[i]>=x:break
            t=c[i]-a[i]/(1-a[i])*(x-c[i])
            z=w*f[i]*(x-c[i])/E(t)
            nodes.append((idx+(i,),t,z))
    need(len(nodes)==1+2**(m-1),'node count')
    h=sum(z for _,_,z in nodes)
    need(h<18,'mass')
    counts=Counter()
    for idx,x,w in nodes:
        j=len(idx)
        counts[j]+=1
        if not j:continue
        b=F(1)
        for u,v in zip(idx,idx[1:]):
            b*=F(u-v,m)
        need(F(1,8192*m)**j*b<=w/h<=F(256,m)**j*b,'path probability')
    for j in range(1,m):
        need(counts[j]==(m if j==1 else comb(m-1,j)),'level count')
        y=sorted(x for idx,x,_ in nodes if len(idx)<=j)
        need(min(v-u for u,v in zip(y,y[1:]))>=F(1,32*m)**j,'spacing')
    for d in range(3,m):
        groups={}
        for idx,x,w in nodes:
            if len(idx)>=d-1:
                groups.setdefault(idx[-(d-2):],[]).append(x)
        need(len(groups)<=comb(m-2,d-2),'suffix groups')
        need(max(max(z)-min(z) for z in groups.values())<=F(3,m)**(d-2),'group diameter')
    return len(nodes)

def counts():
    for m in range(7,301):
        S=1
        prev=1
        for d in range(1,m):
            z=S+(comb(m-1,d) if d>1 else m)
            if d>=3:
                need(S-prev>=comb(m-2,d-2),'groups fit')
                need(S<=4**d*(S-prev),'proportion')
            if 16*d<m:
                need(comb(m-1,d+1)>=4*z,'large sample')
            prev,S=S,z
        need(S==1+2**(m-1),'total')
    for n in range(3,15):
        for j in range(2,n+1):
            hist=[Counter() for _ in range(j-1)]
            for a in combinations(range(1,n+1),j):
                for i,(u,v) in enumerate(zip(a,a[1:])):hist[i][v-u]+=1
            for counter in hist:
                for t in range(1,n):
                    need(counter[t]==comb(n-t,j-1),'gap distribution')
    print('PASS level counts and suffix budgets through m=300, exact spacings of uniform subsets through n=14')

if __name__=='__main__':
    constants()
    counts()
    tested=[tree(m) for m in range(7,12)]
    print('PASS exact path weights, spacings and suffix diameters for m=7..11,',sum(tested),'nodes')

