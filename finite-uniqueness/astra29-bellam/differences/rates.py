"""Exact transforms and optimal constants for the finite-support guarantee.
Uses the error radius certified by major.py. All comparisons are rational."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import csv,sys
from major import Box

H=F(1,2500)
def polynomial_norm(a):
    return sum(z.mag()*H**i for i,z in enumerate(a))
def scaled(z,E,j):
    """Uniform lower bound on the derivative with respect to -h of
    normalized finite differences, after paying for both endpoint errors."""
    m=z[1].l*F(j*(j+1),2)/(1+j*H)**(j+2)
    for n,x in enumerate(z[2:],2):
        c=comb(j+n-1,j)
        assert n-1>(j+1)*j*H
        if x.h>0:m-=x.h*(n-1)*c*H**(n-2)
    return m/(1+H)-2**(j+1)*E/(factorial(j)*H**(j+3))
def diff(z,E,j):
    v=factorial(j)*z[1].l/(1+j*H)**(j+1)
    v-=sum(x.mag()*H**(i-1)*factorial(i+j-1)/factorial(i-1) for i,x in enumerate(z) if i>=2)
    return v-2**j*E/H**(j+1)
def signcheck(name,fn,z,e,ordmax):
    res=[fn(z,e,j) for j in range(1,ordmax+1)]
    print('tail',name,'lower bounds',*[Box(x).display(9) for x in res])
    assert min(res)>0

def transforms(rows,L):
    assert L==12
    for label,z,e,jmax in rows:
        signcheck('normalized '+label,scaled,z,e,4)
        if label=='gamma':y=z[1:];error=e;g=z
    c=y[0]
    bound=F('.14')
    assert c.l-sum(x.mag()*H**j for j,x in enumerate(y) if j)-error/H>bound
    # C/Y = 1 + beta h + A h^2 + ...
    p=[Box(1)]
    for j in range(1,len(y)):
        p.append(-c.inv()*sum((y[i]*p[j-i] for i in range(1,j+1)),Box()))
    rem=sum(x.mag()*t.mag()*H**(i+j) for i,x in enumerate(p) for j,t in enumerate(y) if i+j>=len(y))
    e=(rem+polynomial_norm(p)*error/H)/bound
    beta,A=p[1],p[2]
    assert beta.l>0 and A.l>0
    print('limit beta',beta.display(),'limit A',A.display())
    signcheck('beta',diff,p[1:],e/H,3)
    signcheck('-A',diff,[-x for x in p[2:]],e/H**2,2)
    return g,beta,A

def table(g,beta,A,path):
    values={'gamma':[],'K':[],'beta':[],'-A':[]}
    with Path(path).open(newline='') as fp:
        seq=csv.reader(fp)
        assert next(seq)==['k','m','gamma_lower','gamma_upper','K_lower','K_upper']
        for k,m,a,b,x,y in seq:
            m=int(m)
            if m>2505:break
            assert m+1==int(k) and m==len(values['K'])+7
            t=Box(a,b)
            values['gamma'].append(t);values['K'].append(Box(x,y))
            z=g[1]*(t+-g[0]).inv()+(-m)
            values['beta'].append(z)
            values['-A'].append(m*(beta+-z))
    for name,order in [('gamma',4),('K',4),('beta',3),('-A',2)]:
        u=values[name];assert len(u)==2499
        for j in range(1,order+1):
            u=[x+-y for x,y in zip(u,u[1:])]
            test=u
            if name in ['gamma','K']:
                z=[F(m**(j+1),factorial(j))*x for m,x in enumerate(u,7)]
                test=[y+-x for x,y in zip(z,z[1:])]
                print('initial normalized',name,j,z[0].display(12))
            assert len(test)>=2493
            lo=min(x.l for x in test[:2493])
            print('finite',name,'order',j,'margin',Box(lo).display(23))
            assert lo>0
    print('initial beta',values['beta'][0].display(20),'initial A',(-values['-A'][0]).display(20))
    print('PASS normalized differences, beta and A, all m >=7')

def run(rows,L,path):
    result=transforms(rows,L)
    table(*result,path)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    import major
    major.load(sys.argv[1])
    e,L=major.accuracy()
    run(major.signs(e,L,False),L,sys.argv[2])
