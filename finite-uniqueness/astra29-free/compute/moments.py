#!/usr/bin/env python3
"""Check the first truncated moment obstruction by exact integer elimination.
The input consists of rigorously rounded value bounds, never floating-point data.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
U=10**58

def check(ok,reason):
    if not ok:
        raise ArithmeticError(reason)

def dec(f):
    return f'{float(f):+.12g}'        # diagnostics only

def load(path):
    lines=path.read_text().splitlines()
    check(lines[0].split()[:5]==['k','K_lo','K_hi','welfare_lo','welfare_hi'],'columns')
    def exact(s):
        x=F(s)*U
        check(x.denominator==1,'decimal precision')
        return x.numerator
    out=[]
    for i,s in enumerate(lines[1:72],8):
        k,a,b,c,d,*_=s.split()
        check(int(k)==i,'row order')
        a,b,c,d=map(exact,(a,b,c,d))
        check(0<a<=b and 0<c<=d<U,'bounds')
        out.append(((a,b),(c,d)))
    check(len(out)==71,'coverage k=8..78')
    return list(zip(*out))

def diff(vals):
    return [(l-y,h-x) for (l,h),(x,y) in zip(vals,vals[1:])]

def matrix(vals,n,sign):
    # The matrix is centered at 2U times the midpoint Hankel matrix.
    # Every symmetric entrywise perturbation has operator norm <= n*eta.
    check(len(vals)>=2*n-1,'moments')
    eta=max(h-l for l,h in vals[:2*n-1])
    return [[sum(vals[i+j])+(sign*n*eta if i==j else 0)
             for j in range(n)] for i in range(n)]

def schur(vals,n,sign):
    a=matrix(vals,n,sign)
    d=1
    for i in range(n-1):
        p=a[i][i]
        check(p>0,'a leading principal minor was not positive')
        for j in range(i+1,n):
            for k in range(i+1,n):
                a[j][k],r=divmod(a[j][k]*p-a[j][i]*a[i][k],d)
                check(r==0,'exact division')
        d=p
    return F(a[-1][-1],d*2*U)

def gap(x,n):
    b=schur(x[1:],n,-1)
    c=schur(diff(x),n,-1)
    check(b>0 and c>0,'existence')
    lo,hi=schur(x,n+1,-1),schur(x,n+1,1)
    check(lo<=hi<0,'obstruction')
    print(f'  through k={8+2*n-1}, {n} atoms. Last lower pivots B and C {dec(b)}, {dec(c)}')
    print(f'  obstruction at k={8+2*n}. Last Schur complement in [{dec(lo)}, {dec(hi)}]')
    return lo,hi

def check_values(odds,welfare):
    print('Welfare ratio')
    a,b=gap(welfare,12)
    check(F('-1.5210e-20')<a<=b<F('-1.5209e-20'),'welfare gap')
    print('Odds')
    a,b=gap(odds,28)
    check(F('-1.317e-37')<a<=b<F('-1.314e-37'),'odds gap')
    q=welfare
    for n in range(1,71):
        q=diff(q)
        if n<70:
            check(all(a>0 for a,b in q),'early differences')
        if n==50:
            l=4*q[0][0]-44*q[1][1]+121*q[2][0]
            h=4*q[0][1]-44*q[1][0]+121*q[2][1]
            check(U*F('-2.729e-14')<l<=h<U*F('-2.728e-14'),'linear polynomial')
            print('  (2-11t)^2 (1-t)^50',dec(F(l,U)),dec(F(h,U)))
        if n in (69,70):
            a,b=map(lambda x:F(x,U),q[0])
            if n==69:
                check(F('5.62368e-15')<a<=b<F('5.62369e-15'),'order 69')
            else:
                check(F('-1.99623e-15')<a<=b<F('-1.99622e-15'),'order 70')
            print('  alternating difference at k=8, order',n,dec(a),dec(b))
    q=odds
    for n in range(1,71):
        q=diff(q)
        check(all(a>0 for a,b in q),'odds differences')
    print('  all odds differences positive through order 70 within k=8..78')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--compare',action='store_true',help='also check the gradient-certified rows')
    args=ap.parse_args()
    first=load(ROOT/'results/counterexample.tsv')
    print('Value-only secants')
    check_values(*first)
    if args.compare:
        second=load(ROOT/'results/accurate.tsv')
        print('Gradient estimate')
        check_values(*second)
        check(all(max(a,c)<=min(b,d) for s,t in zip(first,second) for (a,b),(c,d) in zip(s,t)),'intersection')
        print('PASS both calculations agree on all 142 enclosures')
    else:
        print('PASS secant certificate')
if __name__=='__main__':
    main()
