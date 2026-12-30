"""Exact finite price and energy checks for P3--P13, P24--P32.
This is a regression check, independent of the interval cover in run.py.
All random choices use a fixed seed. It needs only the standard library and C++20.
"""
from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
from random import Random
import os, subprocess, tempfile

if not __debug__:
    raise RuntimeError("run without -O")
root = Path(__file__).resolve().parents[1]
rng = Random(92301709)
N = rng.randint
one = F(1)
zero = F(0)


def dot(a, b):
    return sum((x*y for x,y in zip(a,b)), zero)


def gain(c, f, v):
    return sum((u*max(zero,v-x) for x,u in zip(c,f)), zero)


def prices(c, f, v):
    """Scan price intervals to compute cutoffs by ordinary profits."""
    cum=list(accumulate(f))
    out=[zero]*len(c)
    for j in range(1,len(c)):
        if c[j]>=v:
            continue
        target=max((v-c[i])*cum[i] for i in range(j,len(c)))
        for i in range(j):
            if (v-c[i])*cum[i]>=target:
                out[j]=min(c[i+1], v-target/cum[i])
        assert out[j]<c[j]
    return out


def trade(c,f,v,p):
    # reserve and costs are all candidates for profit maximization
    cand=[p]+[x for x in c if x>=p]
    def key(t):
        prob=sum(u for x,u in zip(c,f) if x<=t)
        return prob*(v-t),-prob,-t
    t=max(cand,key=key)
    return t if key(t)[0]>0 else -one


def cells(U,l,h):
    b=[y-x for x,y in zip(l,h)]
    q=[U-y-sum(b[i+1:]) for i,y in enumerate(h)]
    W=U-sum(b)
    V=W
    for u,r in zip(b,q):
        assert 0<u<r
        V*=r/(r-u)
    return b,q,W,V


def pack(c,f,v,d=zero):
    cum=list(accumulate(f))
    E=lambda x:gain(c,f,x)
    th=prices(c,f,v)
    b=[p*(v-x) for x,p in zip(c,f)]
    l=[];h=[];H=0;Q=0
    for i in range(1,len(c)):
        if b[i]==0: continue
        x=min(E(c[j])-sum(b[i:j+1]) for j in range(i,len(c)))
        assert x==sum(b[:i])-max((v-c[j])*cum[j] for j in range(i,len(c)))
        if E(th[i])>0: assert E(th[i])<=x
        for p in [zero,th[i],(c[i]+th[i])/2]:
            if p<th[i]:assert trade(c,f,v,p)<c[i]
            if p>th[i]:assert trade(c,f,v,p)>=c[i]
        if x<=d: continue
        if h: assert h[-1]<=x
        l.append(x);h.append(x+b[i])
        assert h[-1]<=E(c[i])
        H+=1
        if x==E(th[i]): Q+=1
    b,q,W,V=cells(E(v),l,h)
    assert V<=v-c[0]
    return l,h,V,H,Q


def dual_budget(U,l,h,k,right):
    """Compute V'/V by the exact product rule, with moving left or right endpoint."""
    def mul(a,b):
        return a[0]*b[0], a[0]*b[1]+a[1]*b[0]
    def sub(a,b):
        return a[0]-b[0], a[1]-b[1]
    def inv(a):
        return 1/a[0],-a[1]/(a[0]**2)
    prod=(one,zero)
    rem=(U,zero)
    for i in reversed(range(len(l))):
        x,y=(l[i],F(i==k and not right)),(h[i],F(i==k and right))
        Q=sub(rem,y)
        width=sub(y,x)
        prod=mul(prod,mul(Q,inv(sub(Q,width))))
        rem=sub(rem,width)
    P=mul(prod,rem)
    return P[1]/P[0]


def inverse(U,v,l,h):
    b,q,W,V=cells(U,l,h)
    Fm=[one]
    for u,r in zip(reversed(b),reversed(q)):
        Fm.append(Fm[-1]*(1-u/r))
    Fm=Fm[::-1]
    mass=[Fm[0]]+[y-x for x,y in zip(Fm,Fm[1:])]
    c=[v-V]+[v-r/f for f,r in zip(Fm[1:],q)]
    assert min(mass)>0 and min(c)>=0 and all(y>x for x,y in zip(c,c[1:]))
    E=lambda x:gain(c,mass,x)
    assert E(v)==U and dot(c,mass)==v-U
    th=prices(c,mass,v)
    assert [E(x) for x in th[1:]]==l and [E(x) for x in c[1:]]==h
    D=[1/(r*(r-u)) for r,u in zip(q,b)]
    C=[]
    for i,r in enumerate(q):
        t=-1/W+dot(b[:i],D[:i])+1/(r-b[i])
        C.append(t)
        assert -t==dual_budget(U,l,h,i,False)
        assert t+b[i]*D[i]==dual_budget(U,l,h,i,True)
        if i:
            g=l[i]-h[i-1]
            assert q[i-1]-r==g
            assert t-C[i-1]==g/(q[i-1]*r)+b[i]*D[i]
    # P13 has strictly positive difference; use the explicit positive terms of -log(1-x)
    # as well as a direct comparison of the two occupied reciprocal integrands.
    for a,r in zip(b,q):
        for i in range(1,4):
            x=i*a/4
            assert 1/(r-x)>1/r and 0<x/r<1
    assert (pack(c,mass,v)[0:2])==(l,h)


def packing():
    count=kept=direct=cases=ties=0
    for case in range(260):
        s=N(2,8)
        c=list(map(F,sorted(rng.sample(range(1,101),s))))
        c=[zero if case%3==0 else F(N(0,int(c[0])-1))]+c
        f=list(map(F,[N(1,14) for _ in c]))
        f=[x/sum(f) for x in f]
        T=c[-1]
        vals=[F(N(1,140)),T,T+N(1,35)]
        v=sum(max(x,T) for x in vals)/3
        U=v-dot(c,f)
        for h0 in (v,T):
            l,h,V,H,Q=pack(c,f,h0)
            count+=s;kept+=H;direct+=Q
            inverse(h0-dot(c,f),h0,l,h)
        E=lambda x:gain(c,f,x)
        xs=[E(t) for t in c]
        L=E(T)
        ys=set(xs)
        part=[]
        for w in vals:
            theta=prices(c,f,w)
            part.extend((E(t),p*(w-a)/3) for a,p,t in zip(c,f,theta) if a<w)
            ys.update(E(t) for t in theta)
        ys=sorted(ys)
        for x in ys:
            lhs=sum(a for u,a in part if u>x)
            for y in ys:
                if y<x:continue
                rhs=y-x+sum((v-a)*p for a,p,q in zip(c,f,xs) if q>y)
                assert lhs<=rhs
                cases+=1
        assert U>=L
    for m in range(1,11):
        u=F(7);v=F(12)
        step=F(2,m+1)
        l=[1+i*step for i in range(m)]
        h=[x+step for x in l]
        inverse(u,v,l,h)
        ties+=m
    assert kept>500 and 0<direct<kept
    print("PASS exact bids, interval packing and inverse",count,kept,direct,"adjacent tied edges",ties)
    print("PASS mixed value upper tails P10",cases)



def trials():
    edges=movements=oldlow=tests=0
    for case in range(96):
        m=N(2,5)
        R=F(N(4,20),100)
        V=1+R
        b=R*F(N(2,6),6)
        # random low distribution with E(top)=b
        n=N(1,4)
        lc=[zero]+[F(k,20) for k in sorted(rng.sample(range(1,20),n-1))]+[one]
        lf=[F(N(1,6),100) for _ in range(n)]
        lf=[1-sum(lf)]+lf
        scale=b/(1-dot(lc,lf))
        lc=[x*scale for x in lc]
        M=dot(lc,lf)
        assert lc[-1]==M+b
        ca=[];fa=[];C=one
        for i in range(m):
            u=F(N(2,9),100)
            inc=C*u/(1-u)
            C+=inc
            y=one-F(i//2,20)
            fa.append(inc);ca.append(V-y/C)
        a=sum(f*(V-x) for f,x in zip(fa,ca))
        delta=(C-1)*V-a
        K=delta/(R*F(2,5))
        d,c=delta/K,C/K
        orig=lc+[x+M for x in ca]
        ff=lf+fa
        assert dot(orig,ff)==delta+C*M
        # Pick allowed children freely. Some are strictly below the top low cost.
        children=[]
        G=zero
        def branch(v,pr,isroot):
            nonlocal G,edges,oldlow
            th=prices(orig,ff,v)[len(lf):]
            for i,(k,f) in enumerate(zip(ca,fa)):
                if k+M>=v:continue
                gain0=(v-M-k)*f
                if not isroot:G+=pr*gain0
                assert th[i]>=M+R
                u=th[i] if N(0,3) else th[i]*F(N(1,4),5)
                oldlow+=int(u<M+b)
                x=max(u-M,b)
                wt=pr*gain0/gain(orig,ff,u)
                tw=pr*gain0/gain(orig,ff,M+x)
                assert tw<=wt
                edges+=1
                children.append((v-M,i,x,wt,tw,pr*gain0))
                branch(u,wt,False)
        branch(V+M,one,True)
        W=sum(k[4] for k in children)
        w=1/W;z=a*w
        assert sum(x*tw for _,_,x,_,tw,_ in children)==a
        assert sum(gi for *_,gi in children)==a+G
        assert b<=z<V
        for j in (0,1,2):
            B=(zero if j==0 else R*F(N(1,3),3) if j==1 else R)
            t=B*F(N(1,4),6)
            q=V-B
            if j==0:
                mn=zero;cost=[zero];mass=[one];targets=[]
            elif j==1:
                mn=B*t/(q-t)
                cost=[zero,B+mn];mass=[1-t/q,t/q];targets=[B-t]
            else:
                h=t/2
                mn=t*(R-V*t/4)/(1-h)**2
                cost=[zero,R+mn-h/(1-h),R+mn]
                mass=[(1-h)**2,h*(1-h),h];targets=[R-t,R-h]
            assert dot(cost,mass)==mn and sum(mass)==1
            n0=[max(zero,1-(d+c*mn)/y) for y in targets]
            cn=cost+[x+mn for x in ca]
            fn=mass+fa
            assert dot(cn,fn)==delta+C*mn
            assert [gain(cn,fn,u) for u in prices(cn,fn,V+mn)[1:len(mass)]]==targets
            def low(v):
                return sum(u*max(zero,v-v0)*s for u,v0,s in zip(mass[1:],cost[1:],n0))
            lower=w*low(V+mn)-c*(1+w)*mn
            for v,i,x,wt,tw,gi in children:
                parent=v+mn
                new=mn+max(x,B)
                end=prices(cn,fn,parent)[len(mass)+i]
                assert end>=new and end-mn==prices(orig,ff,v+M)[len(lf)+i]-M
                moved=gi/gain(cn,fn,new)
                assert moved==tw*x/max(x,B)
                if any(k+mn<new for k in ca):assert wt==moved
                lower+=w*moved*low(new)
                movements+=1
            trial=-c*(1+w)*mn
            if j==1:trial+=t*(w+(z-B)/q)*n0[0]
            if j==2:trial+=h*((w+(1-h)*(z-R)+h)*n0[0]+(w+z-R)*n0[1])
            assert lower>=trial
            tests+=1
    assert 0<oldlow<edges and movements==edges*3
    print("PASS exact switch, active prices, low nodes and moved weights",edges,oldlow,movements)
    print("PASS new distributions and inequalities P27-P28, including deletion",tests)



def box_probes():
    """Probe the upper envelope and both lower trial routines at dyadic inputs.
    Test the exact values against the reported outward bounds at several points per box.
    """
    src=(root/'packing/replace.cpp').read_text()
    code=src[:src.index('int main(')]+r"""
int main(){
  envcheck();
  int j;double x,y,z,zz,u,w,r,rr,d,dd,c,cc;
  while(std::scanf("%d%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf",&j,&x,&y,&z,&zz,&u,&w,&r,&rr,&d,&dd,&c,&cc)==13){
     Test a;a.j=j;a.R=I(r,rr);
     printf("%a %a %a\n",a.pack(I(x,y),zz,d,c,u),
             a.lower(r,z,u,dd,cc,.4375),a.lower(r,z,u,dd,cc,.1875));
  }
}
"""
    args=[]
    for j in (1,2):
        for i in range(360):
            r=N(80,500);dr=N(0,26);w=N(400,3600)
            d=N((r+dr)*25//68+1,r-5)
            dd=N(d,r-1)
            x=N(d,r-1);y=N(x,r)
            z=N(r+dr+3,2800)
            c=N(1130,2300)
            args.append((j,tuple(F(v,4096) for v in
                [x,y,z,z+N(0,450),w,w+N(0,110),r,r+dr,d,dd,c,c+N(0,100)])))
    data="".join(str(j)+" "+" ".join(map(lambda v:float(v).hex(),vs))+"\n" for j,vs in args)
    (root/'scratch').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root/'scratch') as d:
        p=Path(d)
        (p/'probe.cpp').write_text(code)
        env=dict(os.environ,TMPDIR=d,LC_ALL='C')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++20',
                        '-ffp-contract=off','-fno-fast-math','-I'+str(root),
                        'probe.cpp','-o','probe'],env=env,check=True,cwd=p)
        lines=subprocess.check_output(['./probe'],cwd=p,input=data,text=True,env=env).splitlines()
    assert len(lines)==len(args)
    upper=positive=lower=strong=0
    for (j,vs),line in zip(args,lines):
        high,*lows=[F(float.fromhex(x)) for x in line.split()]
        for y in (zero,F(1,2),one):
            X,z,w,R,d,c=[(1-y)*a+y*b for a,b in zip(vs[::2],vs[1::2])]
            H=z-X;f=1+w
            A=1-d/X-c*f*X/H
            eta=(X-d)**2/(4*X*d)
            assert c>eta
            lam,B=(2/H, c*f*(z+X)/H**2+c/H) if j==1 else (1/(2*H), 5*c*f*X/(6*H**2)+(c-eta)/H)
            tmax=min(j*(R-X),1/lam)
            for u in range(1,8):
                t=tmax*u/8
                value=t*(A-B*t/(1-lam*t))
                assert value<=high
                positive+=int(value>0)
                upper+=1
                if j==1:
                    mn=t*(X+t)/(H-2*t)
                    exact=t*(1-(d+c*mn)/X)-mn*c*f
                else:
                    beta=X+t/2
                    h=H-t/2
                    mn=t*X/h+t*t*(beta/2-t/3)/(h*h)
                    exact=t*(1-d/X)-mn*(c*f+(c-eta)*t/X)
                assert exact<=value
            for val,coeff in zip(lows,[F(7,16),F(3,16)]):
                T=(vs[6]-vs[9])*coeff
                q=1+R-vs[6]
                M=vs[6]*T/(q-T)
                n=max(zero,1-(d+c*M)/(vs[6]-T))
                trial=T*(w+(z-vs[6])/q)*n-c*f*M
                best=max(zero,trial)
                if j==2:
                    T=(vs[6]-vs[9])*F(9,16)
                    h=T/2
                    M=(R-(1+R)*T/4)*T/(1-h)**2
                    n0=max(zero,1-(d+c*M)/(R-T))
                    n1=max(zero,1-(d+c*M)/(R-h))
                    best=max(best,h*((w+(1-h)*(z-R)+h)*n0+(w+z-R)*n1)-c*f*M)
                assert val<=best
                strong+=int(val>0)
                lower+=1
    assert strong>500 and positive>200
    print("PASS exact upper tests P32",upper,"positive",positive,"lower trial tests",lower,"positive",strong)


if __name__=='__main__':
    packing()
    trials()
    box_probes()

