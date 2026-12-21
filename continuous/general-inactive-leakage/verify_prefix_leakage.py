from fractions import Fraction as F
from math import prod
from random import Random

rnd=Random(55170)
count=gates=0
for m in range(3,7):
    for iteration in range(60):
        l=rnd.randrange(1,m)
        cc=sorted(rnd.sample(range(2,250),m))
        c=[F(0)]+[F(x,256) for x in cc]
        ff=[rnd.randrange(1,20) for j in range(m+1)]
        fs=[F(x,sum(ff[:l+1])) for x in ff]
        P=[sum(fs[:i+1]) for i in range(m+1)]
        Q=fs[0]
        K=F(4)+F(rnd.randrange(0,20),100)
        B=lambda v: sum(p*max(0,v-b) for p,b in zip(fs,c))
        Bs=[B(b) for b in c]
        d=min(Bs[1]*K/4,F(1,1024))
        bmax=B(c[l])
        W=E=Z=Hp=Rsum=F(0)
        Pairs=F(0)
        last=[]
        for i in range(l+1,m+1):
            v=F(8+i*2,20)
            if v>1: v=F(9,10)
            w=F(rnd.randrange(1,40),25)
            W+=w
            for j in range(1,l+1):
                if v<=c[j] or not rnd.randrange(0,4): continue
                g=fs[j]*(v-c[j])
                cutoff= c[j]-g/P[j-1]
                if cutoff<=0 or B(cutoff)<=d/K:continue
                H0=F()
                dep=F(0)
                def tree(u,ww,j):
                    global H0,dep
                    H0+=ww;dep+= ww*(K*B(u)-d)
                    if j<1:return
                    for i2 in range(1,j):
                        if u<=c[i2] or not rnd.randrange(0,3):continue
                        gg=fs[i2]*(u-c[i2])
                        vc=c[i2]-gg/P[i2-1]
                        if vc<=0 or B(vc)<=d/K:continue
                        tree(vc,ww*gg/B(vc),i2)
                tree(cutoff,w*g/B(cutoff),j)
                assert dep>0
                E+=dep
                Hp+=H0
                Z+=w*g
                Rsum+= w*g*g/(Bs[j]*P[j-1])
                Pairs+=w*g*(K*Bs[j]-d)/Bs[j]
                last.append((w,g,j,dep))
                count+=1
        if not E:continue
        # Each subtree value coefficient is at most K−d/B; see exact signed telescope.
        N=max(dep/(w*g) for w,g,j,dep in last)*F(101,100)
        U=E*F(9,10)
        S=sum(Bs[j]*P[j-1] for j in range(1,l+1))
        A=K*bmax-d
        assert W>0 and S>0 and N>0 and A>0
        assert E<=A*Hp-K*Q*Rsum
        assert N*Z>=E>=U
        assert Rsum>=Z*Z/(W*S)
        assert U<=A*Hp-K*Q*(U/N)**2/(W*S)
        B0=A*(Hp+W)-U
        assert B0>=0 and B0*B0>=4*A*K*Q*(U/N)**2/S
        gates+=1
print("PASS exact disjoint subtree inequalities",count,"root transitions and",gates,"scalar gates")
