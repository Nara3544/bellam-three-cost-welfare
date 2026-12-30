"""Inversions of the local differences in BENDS using the flow of X1."""
import argparse
from csv import DictReader
from pathlib import Path
from limit import I,ONE,ZERO,UNIT,mul,deriv,display,req
import tmodel as tm
from transport import Flow,Cell,integral,starts,base,overlaps

J=9
H=6
nil=[ZERO]*J
def add(*seq):return [sum(col,ZERO) for col in zip(*seq)]
def scale(v,s):return [x*s for x in v]
def mulh(x,y):
    return [add(*(mul(x[j],y[k-j]) for j in range(k+1))) for k in range(H)]
def sumh(*seq):return [add(*row) for row in zip(*seq)]
def factor(x,n):return [scale(row,n) for row in x]
def jet(b,w):return [a/(w**j) for j,a in enumerate(b.a[:J])]

def loc(c,name):
    b=[jet(x,c.w) for x in [c.b,c.b1,c.b2]]+[nil]*3
    series=[None,b]
    for d in range(2,H):
        series.append(factor(mulh(b,[deriv(x) for x in series[-1]]),UNIT/d))
    def length(j):
        return [nil]+[add(*(scale(series[d][k-d],(j+1)**d-j**d) for d in range(1,k+1)))
                      for k in range(1,H)]
    x,y,z=map(length,[0,1,2])
    one=[[UNIT]+[ZERO]*(J-1)]+[nil]*(H-1)
    def inv(x):return sumh(one,factor(x,-1))
    if name=='peak':
        values=sumh(mulh(inv(x),y),factor(x,-1));d=2
    elif name=='hazard':
        values=sumh(x,factor(y,-2),z);d=3
    else:
        values=sumh(mulh(x,mulh(inv(y),inv(z))),factor(mulh(y,inv(z)),-2),z);d=3
    for k in range(d):req(all(overlaps(v,ZERO) for v in values[k][:3]),'vanishing terms')
    a,b,e=values[d:d+3]
    req(overlaps(a[0],ZERO) and not overlaps(a[1],ZERO),'simple root')
    u=-b[0]/a[1]
    v=-(e[0]+u*b[1]+u*u*a[2])/a[1]
    return u,v

def shrink(o,ref,start,end,left):
    c=Cell(start,end,-1,o)
    for n in range(3):
        if n:c.inhomogeneous(n)
        read=(lambda row:[x.end() for x in row]) if left else starts
        c.step(n,read(ref.Y[n]),read(ref.U[n]))
        if n==0:c.first()
        if n==1:c.J1();c.second()
        if n==2:c.J2();c.third()
    return c

def one(o,name,x):
    j=next(i for i,c in enumerate(o.cells) if c.a.lo>x.hi)
    ref=o.cells[j-1]
    req(ref.a.hi<x.lo,'root inside cell')
    cut=shrink(o,ref,ref.a,x,False)
    c=shrink(o,cut,x,o.cells[j].a,True)
    u,v=loc(c,name)
    b,t,d=base(c.b),base(c.b1),base(c.db)
    span=o.cells[:j-1]+[cut]
    tau=integral((z.w,1/z.b) for z in span)
    s=1+integral((z.w,-z.v1/z.b) for z in span)+u/b-o.boundary_length(o.lo,o.R,1)
    a=(integral((z.w,(z.v1**2-z.v2)/z.b) for z in span)
        +v/b-(u*t+u*u*d/2)/(b*b)-o.boundary_length(o.lo,o.R,2))
    print('Rank',name,'root changes',display(u,16),display(v,16))
    print('Rank',name,'tau',display(tau,23),'offset',display(s,20),'correction',display(a,17))
    req(a.hi<0 or a.lo>0,'nonzero displacement')
    req(tau.lo>0 and tau.hi<ONE,'velocity')
    if not o.quick:req(all((z.hi-z.lo)*10**12<ONE for z in [tau,s,a]),'rank expansion width')
    return tau,s,a

def check(data):
    path=Path(__file__).resolve().parents[1]/'results'
    dists=[[],[],[],[]]
    vals=[[],[],[],[]]
    names=['hazard','early','late','peak']
    for label in ('accurate','separation'):
        with open(path/(label+'.tsv')) as f:
            for row in DictReader(f,delimiter='\t'):
                m=int(row['k'])-1
                if m<499:continue
                a=[int(i[1:]) for i in row['mass_bends'].split(',')]
                targets=[int(row['hazard_bends'].split(',')[-1][1:]),
                         a[-2],a[-1],int(row['peak_rank'])]
                for j,((tau,s,z),i) in enumerate(zip(data,targets)):
                    v=tau*m+s+z/m
                    d=1+(v.lo//ONE)
                    req(d==1+v.hi//ONE,'check resolution')
                    if d!=i:dists[j].append((m+1,d,i))
                    vals[j].append((m+1,i))
    for name,b,t in zip(names,dists,vals):
        print('table',name,'rows',len(t),'different ceilings',len(b),'first',b[:5])
        req(len(t)==7828 and len(b)<10,'finite diagnostics')
    ds=[p-b for (_,p),(_,b) in zip(vals[-1],vals[-2])]
    print('observed changes',[(d,sum(y-x==d for x,y in zip(ds,ds[1:]))) for d in [-1,0,1]])

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--smoke',action='store_true')
    args=ap.parse_args()
    tm.N=16 if args.smoke else 23
    o=Flow(24 if args.smoke else 32,fast=args.smoke).solve()
    o.quick=args.smoke
    info=[one(o,name,x) for name,x in zip(['hazard','early','late','peak'],o.profile.locations())]
    check(info)
    print('PASS rank shifts' if not args.smoke else 'PASS smoke only')
