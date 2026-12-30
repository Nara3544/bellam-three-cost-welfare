"""Cross-check the analytic positive-part integral in 90-digit arithmetic."""
from decimal import Decimal as D, localcontext
from pathlib import Path
from random import Random
import os
import subprocess

def exact(b,v,r,c,p):
    # Work with the normalized intercept and zero, and reciprocal
    # endpoints. Compute the antiderivative via differences of logarithms.
    f=1+r
    z=(1+3*r)/f
    def ratio(x):return f*(1-z/x)*(v/x-1)
    peak=max(D(0),ratio(min(b,D(3),2*z*v/(v+z))))
    if b>3:peak=max(peak,c*(v/3-1))
    def value(l,h,f,z):
        if h<=l:return D(0)
        base=(f+p)*(h-l)
        if z:base-=f*z*(h.ln()-l.ln())
        if p:base-=v*p*((v-l).ln()-(v-h).ln())
        return base
    a=1/z+1/v
    disc=a*a-4*(1+p/f)/(z*v)
    y=D(0)
    if disc>0:
        u=disc.sqrt()
        l=2/(a+u)
        h=2/(a-u)
        y+=value(max(l,D(1)),min(h,b,D(3)),f,z)
    if b>3:y+=value(D(3),min(b,v/(1+p/c)),c,D(0))
    return peak,y

def main():
    root=Path(__file__).resolve().parents[1]
    os.chdir(root)
    (root/'.build/tmp').mkdir(exist_ok=True,parents=True)
    os.environ['TMPDIR']=str(root/'.build/tmp')
    subprocess.run([os.getenv('CXX','c++'),'-std=c++20','-O3','-ffp-contract=off',
                    '-fno-fast-math','-I','src','general/test_low.cpp','-o','.build/test-low'],check=True)
    rng=Random(982374)
    data=[]
    for j in range(3200):
        t=rng.uniform(.225,1.72)
        N=[0,7,11,23][j%4]
        b=[1.,1.00000001,1.25,3.,3.00000001,7.35,rng.uniform(1,3),rng.uniform(3,7.35)][(j//4)%8]
        v=[b,b+2.**-45,rng.uniform(b,30),rng.uniform(b,1300)][(j//32)%4]
        r=[0.,2.**-48,rng.uniform(0,.3),rng.uniform(0,2.)][(j//128)%4]
        c=[1.,rng.uniform(2/3,1)][(j//512)%2]
        M=[0.,.0000003,rng.uniform(.01,2),rng.uniform(2,4)][(j//7)%4]
        data.append((b,v,r,c,M,t,N))
    text='\n'.join(' '.join(map(str,row)) for row in data)+'\n'
    out=subprocess.run(['.build/test-low'],input=text,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(data)==len(out)
    with localcontext() as ctx:
        ctx.prec=90
        for line,row in zip(out,data):
            p,high,up0,up,dual,lo,hi=[D.from_float(float.fromhex(z)) for z in line.split()]
            b,v,r,c,M,t,N=map(D,row)
            peak,i0=exact(b,v,r,c,D(0))
            _,i1=exact(b,v,r,c,p)
            gap=t.exp()-1-(N*(1-(-t/N).exp()) if N else t)
            eps=D('1e-65')
            assert lo<=gap<=hi,(row,gap,lo,hi)
            assert peak<=high+eps and i0<=up0+eps,(row,peak,high,i0,up0)
            assert i1<=up+eps and p*M+i1<=dual+eps,(row,p,i1,up)
    print('PASS 3200 comparisons at 90 digits, including beta=nu and the split at 3')

if __name__=='__main__':main()
