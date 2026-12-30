"""Transfer shape and difference results across the low end using rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
import csv,math,re,sys
class I:
    def __init__(self,l,h=None):
        self.l=F(l);self.h=self.l if h is None else F(h)
        assert self.l<=self.h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,y):
        y=box(y)
        return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __sub__(self,y):return self+(-box(y))
    def __rsub__(self,y):return box(y)+(-self)
    def __mul__(self,y):
        y=box(y);t=[a*b for a in (self.l,self.h) for b in (y.l,y.h)]
        return I(min(t),max(t))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=box(y);assert y.l>0
        return self*I(1/y.h,1/y.l)
    def __rtruediv__(self,y):return box(y)/self
    def inside(self,y):return y.l<=self.l<=self.h<=y.h
def box(y):return y if type(y)==I else I(y)

def seller(t,m):
    r=t['r'];x=1/(1+r)
    a=[t['a'+str(i+1)] for i in range(m)]
    P=[I(1)];q=[r]
    for u in a:
        P.append(P[-1]*(1-u))
        q.append(q[-1]+u)
        assert (5*m*u).l>1 and (5*m*u).h<4
    c=[1-x*y for y in P]
    Fm=[P[-1]/y for y in P]
    Fm[-1]=I(1)
    f=[y*u for y,u in zip(Fm[1:],a)]
    d=[x*y*u for y,u in zip(P,a)]
    for i in range(m-1):
        b=1/a[i]-1/a[i+1]
        assert (6*q[i+1]*b).l>1 and (6*q[i+1]*b).h<5
        if not i:assert b.l>1
        if i+2==m and m>=3:assert b.h<1
    for i in range(m-2):
        z=d[i+2]-2*d[i+1]+d[i]
        b=z/(d[i]*a[i+1]*a[i+2])
        assert b.l>-100 and 50*b.h<-1
        assert (-25000*m**3*z).l>1 and (-m**3*z).h<52
    return c,q,Fm,a,f,d

def compare(low,high,m):
    dif=[]
    for a,b in zip(low[:3],high[:3]):
        for i in range(m+1):
            dif.append(a[i]-b[i])
            if i<m or a is not low[2]:dif.append(b[i+1]-a[i])
    for a,b in zip(low[3:],high[3:]):
        dif += [x-y for x,y in zip(a,b)]+[a[-1]-b[-1]]
    assert len(dif)==9*m+8
    return min(x.l for x in dif)*m*(m+1)

def bound(x):
    n=10**14
    l=x.l*n//1;h=-((-x.h*n)//1)
    return '['+str(l//n)+'.'+str(l%n).zfill(14)+','+str(h//n)+'.'+str(h%n).zfill(14)+']'
def run(root,file):
    if not __debug__:raise RuntimeError('requires assertions')
    rows={}
    with file.open() as f:
        for k,m,t,l,h in list(csv.reader(f))[1:]:
            m=int(m);assert int(k)==m+1
            x=I(l,h)
            assert x.l>0 and x.h-x.l<=F('2e-50')
            assert t not in rows.setdefault(m,{})
            rows[m][t]=x
    assert sorted(rows)==list(range(1,8)) and sum(map(len,rows.values()))==49
    def bounds(txt):return [I(F(float(l)),F(float(h))) for l,h in re.findall(r'\[([^,]+),([^\]]+)\]',txt)]
    for m,line in enumerate((root/'logs/global_close.txt').read_text().splitlines()[1:6],2):
        z=bounds(line);assert len(z)==m+2
        for q,label in zip(z,['r']+['a'+str(i+1) for i in range(m)]+['K']):
            assert rows[m][label].inside(q)
    g={m:v['gamma'] for m,v in rows.items()}
    K={m:v['K'] for m,v in rows.items()}
    with (root/'values.csv').open() as f:
        for k,m,l,h,L,H in list(csv.reader(f))[1:7]:
            m=int(m);assert int(k)==m+1
            if m==7:
                assert K[m].inside(I(L,H)) and g[m].inside(I(l,h))
            else:g[m]=I(l,h);K[m]=I(L,H)
    print('PASS direct enclosure for m=2..6 and agreement at k=8')
    sellers=[seller(z,m) for m,z in rows.items()]
    lo=min(compare(sellers[m-1],sellers[m],m) for m in range(1,7))
    assert 100*lo>1
    print('PASS width bounds, concavity and interlacing m=1..6; minimum scaled margin',bound(I(lo)))
    for title,seq in [('g',g),('K',K)]:
        def normalized(m,j):
            v=sum((-1)**i*math.comb(j,i)*seq[m+i] for i in range(j+1))
            return v*m**(j+1)/math.factorial(j)
        for m in range(1,7):
            for j in range(1,7):
                assert normalized(m,j).l>0
                if j<=4:assert normalized(m,j).h<normalized(m+1,j).l
        print('PASS',title,'D1, D6 at m=1..6; first step',bound(seq[1]-seq[2]))
    coeff=[]
    for row in (root/'logs/differences.txt').read_text().splitlines():
        if row.startswith('coeff '):
            i=len(coeff)
            assert row.startswith('coeff '+str(i)+' ')
            coeff.append(I(*row.split('gamma [')[1].split(']')[0].split(',')))
            if i==2:break
    G,c,c2=coeff;b=-c2/c
    beta={m:c/(g[m]-G)-m for m in range(1,8)}
    A={m:m*(p-b) for m,p in beta.items()}
    for m in range(1,7):
        assert beta[m].l>beta[m+1].h and A[m].h<A[m+1].l
    assert A[1].l>F('.36635')
    print('PASS beta decreasing and A increasing at m=1..6; beta_1',bound(beta[1]),'A_1',bound(A[1]))
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    run(root,Path(sys.argv[1]) if len(sys.argv)>1 else root/'small'/'coordinates.csv')
