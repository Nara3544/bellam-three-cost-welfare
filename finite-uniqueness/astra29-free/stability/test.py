"""Exact arithmetic experiments for (72), (73), (76), (78) and slope identities.
Exercises the zero-weight paths explicitly at simultaneous equalities.
"""
import sys
from pathlib import Path
from random import Random
from fractions import Fraction as Q
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'general'))
from test_motion import Pair, Tree, prefix_score, weights

def expanded(r,a,y,k):
    # Exact adjacent-price recurrence including all zero-weight child paths.
    C=1+r
    q=[r]
    for i in range(1,len(a)):
        q.append(q[-1]+a[i]*y[i])
        C=C/(1-a[i])
    d=C-1-q[-1]
    def U(i,t):
        if not i:return -d
        v=a[i]*(1-t)
        e=1-y[i]
        return U(i-1,t+v)+a[i]*(t-e)*(k+U(i-1,e+v)/(q[i-1]+e+v))
    return U(len(a)-1,Q(1))-1-q[-1]

def need(cond,label):
    if not cond:raise ArithmeticError(label)

def boundary(r,a,K):
    m=len(a)-1
    s=Tree(r,a,[Q(0)]+[Q(1)]*m,K)
    H=weights(s,0)
    t=Pair(0,1)
    d7=sum(n.w*(K-n.value) for n in s.nodes)+H-s.B*(1+H)
    nc=0
    for j in range(1,m):
        x=r+sum(a[1:j+1])
        L=sum(a[j+1:])
        score=sum(a[i]*s.root.children[i].value for i in range(j+1,m+1))
        post=score+L*H
        pre=Q(0)
        for n in s.nodes:
            if n.i<=j:continue
            l=1-n.p/s.P[j]
            u=prefix_score(s,j,l+t,True)
            post-=n.w*((1+x)*(K-n.value)+u.v+(1-l)*u.d)
        for i in range(1,j+1):
            value=-prefix_score(s,i-1,0)-H
            for n in [s.root]+s.nodes:
                if n.i<=i:continue
                l=1-n.p/s.P[i]
                u=prefix_score(s,i-1,a[i]*(1-l)+t)
                value+=n.w*l*u.d
                if n is not s.root:
                    value-=n.w*(K-n.value+u.v)
            pre+=a[i]*value
        yp=[Q(0)]+[1-t]*j+[Q(1)]*(m-j)
        ys=[Q(0)]+[Q(1)]*j+[1+t]*(m-j)
        up=expanded(r,a,yp,K)
        us=expanded(r,a,ys,K)
        need(up.v==s.F==us.v,'boundary tree')
        need(up.d==pre and us.d==post,'F12,F13 at a boundary')
        need(post-pre==s.F-(1+r)*d7,'radial identity')
        nc+=1
    return nc

def patterns():
    # All admissible active sets for seven positive costs.
    r=Q(91,1000)
    a=[Q(0)]+[Q(x,1000) for x in (48,60,68,76,81,86,90)]
    count=set()
    for bits in range(63):
        y=[Q(0),Q(1)]
        for j in range(6):y.append(y[-1]-Q((bits>>j)&1,100000))
        s=Tree(r,a,y,Q(9,2))
        positions={n.p for n in s.nodes}
        need(len(positions)==len(s.nodes)==64+bits,'support cardinality')
        G=sum(n.w*n.D for n in s.nodes)
        H=weights(s,0)
        K=(s.C+s.d*H)/G
        need(expanded(r,a,y,K)==0,'odds')
        for i,n in s.root.children.items():
            if i>=2:need(s.b[i-1]-n.p==s.P[i-1]*(y[i-1]-y[i]),'adjacent gap')
        # Offsetting every price by b increases the odds by C*b*(1+H)/G.
        b=Q(1,10000)
        kk=K+b*s.C*(1+H)/G
        need(kk*G-(s.d+s.C*b)*H==s.C*(1+b),'offset odds')
        count.add(len(positions)+1)
    need(count==set(range(65,128)),'all 63 counts')
    return len(count)

def main():
    rng=Random(839641)
    n=0
    for m in range(3,9):
        for j in range(3):
            r=Q(rng.randrange(80,150),1000)
            a=[Q(0)]+[Q(rng.randrange(45,99),1000) for i in range(m)]
            n+=boundary(r,a,Q(rng.randrange(41,49),10))
    print('PASS exact two-sided identities,',n,'cuts at fully tied profits')
    print('PASS exact tree positions, odds and counts for',patterns(),'admissible active sets (k=8)')

if __name__=='__main__':main()
