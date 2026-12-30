#!/usr/bin/env python3
"""Value-only, integer-certified secant estimates for the welfare counterexample.
No analytic gradient code or interval engine is imported. All units are dyadic.
"""
import argparse
from fractions import Fraction
from math import prod
import os
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parent.parent
COORD=1<<120
STEP=1<<18                           # physical displacement 2^-102
BITS=304
U=1<<BITS
CENTERS=ROOT/'results/counterexample-centers.txt'
VALUES=ROOT/'results/counterexample.tsv'

def check(ok,reason):
    if not ok:
        raise ArithmeticError(reason)

def ceildiv(a,b):
    return -((-a)//b)

def chart_input():
    def convert(x):
        scaled=Fraction(float.fromhex(x))*COORD
        check(scaled.denominator==1,'chart grid')
        return scaled.numerator
    boxes={}
    for line in (ROOT/'.build/charts.txt').read_text().splitlines():
        m,*data=line.split()
        m=int(m)
        check(len(data)==2*(m+3) and m not in boxes,'chart input')
        xs=list(map(convert,data))
        boxes[m]=list(zip(xs[::2],xs[1::2]))
    return boxes

def export_centers():
    def point(x):
        return round(COORD*sum(Fraction(float.fromhex(t)) for t in x.split(',')))
    raw=subprocess.run([str(ROOT/'.build/fast'),*map(str,range(7,78))],check=True,
                       env=dict(os.environ,STAGES='3'),text=True,capture_output=True).stdout
    with CENTERS.open('w') as f:
        for line in raw.splitlines():
            m,*coords=line.split()
            print(m,*map(point,coords),file=f)

def valid_trial(points,box):
    r,*a=points
    m=len(a)
    Q=sum(points)
    rbox,Qbox,kbox,*stages=box
    check(Qbox[0]-rbox[1]>=COORD//4 and 20*(r-STEP)>COORD and Q+STEP<COORD,'domain')
    for (lo,hi),x in zip([rbox,Qbox,*stages],[r,Q,*a]):
        check(lo<=x-STEP and x+STEP<=hi,'chart perturbations')
    check(a[0]>STEP and all(x+2*STEP<y for x,y in zip(a,a[1:])),'order')
    q=[r]
    for x in a:
        check(x+STEP<min(COORD//2,q[-1]-STEP),'stage bounds')
        q.append(q[-1]+x)
    # Bound alpha*(Q-z) for every matrix and all perturbed points.
    p,d=max((((a[i-1]+STEP)*(Q-q[i]+2*STEP),(q[i]-STEP)*COORD)
             for i in range(1,m+1)),key=lambda t:Fraction(*t))
    check(0<p<d,'tail ratio')
    n=2
    while 40*U*p**(n+1)>d**(n+1):
        n+=1
    return q,n,kbox

def matrix(x,z,n):
    # Rows of the truncated polynomial transfer, affine coordinate last.
    # The true matrix differs componentwise by <=(2*n+6)/U.
    a=z-x
    check(0<a<x and 2*a<COORD,'matrix')
    first=[U]+[0]*n
    second=[0,U*a//z]
    for j in range(2,n+1):
        second.append(second[-1]*a//z)
    rows=[]
    for i in range(n+1):
        rows.append([b+c for b,c in zip(first,second)]+[0,U*a//x if i==0 else 0])
        if i==n:
            break
        first=[(v*a+w*(COORD-a))//COORD for v,w in zip(first,[0]+first)]
        second=[a*(v-w)//COORD for v,w in zip(second,[0]+second)]
    ag=a*U//COORD
    rows.extend([[0,ag]+[0]*(n-1)+[U,ag],[0]*(n+2)+[U]])
    return rows,2*n+6

def mv(mat,vec,transpose=False):
    rows,b=mat
    v,c=vec
    if transpose:
        rows=list(zip(*rows))
    check(len(rows)==len(v) and all(len(row)==len(v) for row in rows),'dimension')
    # One common radius in the maximum norm.
    sup=max(sum(map(abs,row)) for row in rows)
    rad=1+ceildiv(b*sum(map(abs,v))+c*sup+len(v)*b*c,U)
    return [sum(x*y for x,y in zip(row,v))>>BITS for row in rows],rad

def dot(p,q):
    x,b=p
    y,c=q
    z=sum(a*d for a,d in zip(x,y))
    e=b*sum(map(abs,y))+c*sum(map(abs,x))+b*c*len(x)
    return (z-e)//U,ceildiv(z+e,U)

def profile(q,n):
    m=len(q)-1
    mat=[None]+[matrix(x,z,n) for x,z in zip(q,q[1:])]
    # v_0,...,v_N, already accumulated G, affine 1.
    suffix=[None]*m+[([0]*(n+2)+[U],0)]
    for i in reversed(range(1,m+1)):
        suffix[i-1]=mv(mat[i],suffix[i])
    h=([U]+[0]*(n+1)+[U],0)
    g=([0]*(n+1)+[U,0],0)
    prefix=[(h,g)]
    for i in range(1,m):
        h,g=mv(mat[i],h,True),mv(mat[i],g,True)
        prefix.append((h,g))

    def val(j=None,sign=0):
        qq=list(q)
        if j is None:
            y=suffix[0]
            l=0
        else:
            qq[j]+=sign*STEP
            l=max(0,j-1)
            b=min(m,j+1)
            y=suffix[b]
            for i in reversed(range(l+1,b+1)):
                y=mv(matrix(qq[i-1],qq[i],n),y)
        h1,h2=dot(prefix[l][0],y)
        g1,g2=dot(prefix[l][1],y)
        S=(COORD+qq[-1])*U//COORD
        den=prod(COORD+x-z for x,z in zip(qq,qq[1:]))
        num=(COORD+qq[0])*COORD**(m-1)*U
        d1,d2=num//den-S,ceildiv(num,den)-S
        check(0<d1<=d2 and U<=h1<=h2 and 0<g1<=g2,'signs')
        return S+d1*h1//U,S+ceildiv(d2*h2,U),g1,g2
    return val

def certify(points,box):
    q,n,(kl,kh)=valid_trial(points,box)
    val=profile(q,n)
    b1,b2,g1,g2=val()
    k1,k2=b1*U//g2,ceildiv(b2*U,g1)
    check(kl*U<=k1*COORD<=k2*COORD<=kh*U,'odds')
    # Each secant uses K at the unperturbed point as a constant.
    tail=norm2=0
    for j in reversed(range(len(q))):
        upper=max((b*U-k1*g)*COORD for _,b,g,_ in (val(j,-1),val(j,1)))
        check(upper>=0,'incompatible secants')
        tail+=ceildiv(upper,U*STEP)
        norm2+=tail**2
    k1-=ceildiv(512*norm2,U)
    check(k1>0,'positive minimum')
    return k1,k2,k1*U//(U+k1),ceildiv(k2*U,U+k2),n

def decimal(x,up):
    t=10**58
    z=ceildiv(x*t,U) if up else x*t//U
    return f'{z//t}.{z%t:058d}'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--export',action='store_true',help='refresh dyadic guesses from the untrusted Newton solver')
    ap.add_argument('--one',type=int,help='validate a single row by k')
    args=ap.parse_args()
    if args.export:
        export_centers()
    boxes=chart_input()
    lines=CENTERS.read_text().splitlines()
    check(len(lines)==71,'centers')
    output=['k\tK_lo\tK_hi\twelfare_lo\twelfare_hi\tN']
    for i,line in enumerate(lines,7):
        m,*p=map(int,line.split())
        check(m==i and len(p)==m+1,'coverage')
        if args.one is not None and m+1!=args.one:
            continue
        a,b,c,d,n=certify(p,boxes[m])
        row='\t'.join([str(m+1),decimal(a,False),decimal(b,True),decimal(c,False),decimal(d,True),str(n)])
        output.append(row)
        if args.one is not None:
            print(row)
            return
        if m%10==0:
            print('Certified through k',m+1,flush=True)
    check(len(output)==72,'counterexample range')
    VALUES.write_text('\n'.join(output)+'\n')
    print('PASS all 71 value-only certificates, k=8..78')
if __name__=='__main__':
    main()
