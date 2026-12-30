"""Independent tests for global/DESCENT.md. No numerical theorem input."""
import csv,random
from fractions import Fraction as F
from pathlib import Path
import identity,descend
from small.refine import B,Z,S,evaluate

def exact():
    gen=random.Random(2608429)
    count=steps=0
    for m in range(1,8):
        for j in range(6):
            z=[F(gen.randrange(1,13),11)]+[F(gen.randrange(1,8),11) for k in range(m)]
            if j%2 and m>1:
                for i in range(1+j%3,m+1,2):z[i]=F(0)
            K,g=descend.objective(z)
            def T(y,K):
                q,_,_,W,_=identity.rows(y[0],y[1:],K)
                return 1+q[-1]-W(m,1)[0]
            c=T(z,identity.J(K,1))
            assert isinstance(K,F) and c.x==0 and c.y<0
            w=[F(gen.randrange(-8,9),13) for i in z]
            d=T([identity.J(v,h) for v,h in zip(z,w)],K)
            assert d.y==(-K*c.y)*sum(v*h for v,h in zip(g,w))
            count+=1
            if m<=4:
                u,f,h,s2=descend.step(z,(K,g))
                assert all(isinstance(x,F) for x in u)
                assert s2>0 and 0<h<=1 and descend.valid(u) and f<=K*(1-h*s2/2)<K
                assert T(u,f)==0
                steps+=1
    print('PASS exact full-prefix derivative tests',count,'rational steps',steps,flush=True)

def boxes():
    vals={k:{} for k in range(1,8)}
    with Path('small/coordinates.csv').open() as src:
        for d in csv.DictReader(src):
            l=F(d['lower'])*S;u=F(d['upper'])*S
            vals[int(d['m'])][d['coordinate']]=B(int(l),-((-u)//1))
    return vals

def boundary(vals):
    total=0
    for m,v in vals.items():
        z=[v[key] for key in ['r']+['a'+str(i+1) for i in range(m)]+['K']]
        bounds=[]
        for j in range(1,m+2):
            x=z[:j]+[Z]+z[j:]
            F,D=evaluate(x)
            G=-D[-1][-1]
            assert G.l>0 and F[j].h<0
            assert all(w.l<=0<=w.h for i,w in enumerate(F) if i!=j)
            b=-F[j]/G
            bounds.append((m*b.l*10**6//S,-((-m*b.h*10**6)//S)))
            total+=1
        print('PASS m',m,'insertions',m+1,'-m*df in 1e-6 units',min(v[0] for v in bounds),
              max(v[1] for v in bounds),flush=True)
    print('PASS all insertion derivatives',total,flush=True)

def examples(vals):
    print('binary64 examples only')
    for m,v in vals.items():
        z=[2.0]+[0.0]*(m-1)+[.98]
        y,f,n,s2,flag=descend.solve(z)
        assert flag=='tolerance' and s2<=1e-14 and abs(f-v['K'].mid/S)<1e-10
        print('m',m,'steps',n,'K',format(f,'.12f'),'sigma',format(s2**.5,'.3g'))
    print('PASS examples from r=2, a=(0,...,0,.98)')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    exact()
    v=boxes()
    boundary(v)
    examples(v)
