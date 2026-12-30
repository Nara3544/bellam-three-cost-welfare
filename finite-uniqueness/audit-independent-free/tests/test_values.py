"""Test integer enclosures with a separately expanded tree over rational numbers."""
from fractions import Fraction as F
from pathlib import Path
import math, random, sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent / 'extras'))
from fixed import I, compute, req, ONE
from identity import full, Jet

def run():
    rng=random.Random(7135)
    comparisons=0
    for n in range(48):
        m=1+n%6
        a=[F(rng.randrange(3,13),100) for i in range(m)]
        r=F(rng.randint(2,17),101)
        B=full(a,r,0)
        G=B-full(a,r,1)
        K=B/G
        gc=[]
        for j in range(m+1):
            v=full([Jet(x,int(j==i+1)) for i,x in enumerate(a)],Jet(r,int(j==0)),K)
            req(v.v==0,"true objective")
            gc.append(v.d)
        for order in (2, 9, 23):
            k,g,t,_=compute(I.rational(r),list(map(I.rational,a)),order)
            for i,(a0,y) in enumerate(zip([k,t]+g,[K,G]+gc)):
                req(a0.contains(y),(n,i,order,a0,float(y)))
                comparisons+=1
    print('PASS exact rational tree, 48 profiles, moment orders 2 9 23,',comparisons,'checks of odds, denominator and derivatives')
if __name__=='__main__':run()
