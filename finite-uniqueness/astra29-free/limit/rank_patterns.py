"""Rotation boxes, exact finite words and frequency bounds for the four ranks."""
import argparse
from itertools import permutations
from math import prod
from limit import I,ONE,UNIT,ZERO,rng,display,req

STEPS2=(35285920505342006189175233915064,14255819999944057732419661743580)
STEPS4=(-81970361679841182605410587200213460011,
        -119859558367850199922818414579989060928,
         51662030387284656787924684827104450321,
         142758685858274928344442938857493449370)

def rectangle(rates,steps):
    d=len(rates)
    def centered(x):
        n=(x.lo+ONE//2)//ONE
        y=x-n
        req(2*y.mag()<=ONE,'translation')
        return y
    rows=[[centered(r*n) for r in rates] for n in steps]
    det=ZERO
    for p in permutations(range(d)):
        sign=(-1)**sum(a>b for j,b in enumerate(p) for a in p[:j])
        det+=sign*prod(row[k] for row,k in zip(rows,p))
    req(det.lo>0 or det.hi<0,'independent translations')
    eps=I(max(sum(x.mag() for x in col) for col in zip(*rows)))/2
    print('dimension',d,'distance',display(eps,21),'abs(det) scaled 1e45',
          display(det*(10**45) if det.lo>0 else -det*(10**45),6))
    return eps

def words(t,n,diam):
    req(n>=1,'positive length')
    b=[(ZERO,0),(UNIT,n+1)]
    mask=0
    for j in range(1,n+1):
        x=t*j
        k=x.lo//ONE
        req(x.hi<(k+1)*ONE and x.lo>k*ONE,'word endpoint')
        b.append((k+1-x,j))
        if k>(t.lo*(j-1))//ONE:mask+=1<<(j-1)
    b.sort(key=lambda z:z[0].lo)
    ans={}
    for (l,i),(r,_) in zip(b,b[1:]):
        req(r.lo-l.hi>diam.hi,'non-overlap and accessible cells')
        if i:
            mask+=1<<(i-1)
            if i!=n:mask-=1<<i
        req(mask not in ans and 0<=mask<(1<<n),'distinct words')
        ans[mask]=(l,r)
    req(len(ans)==n+1,'word count')
    return ans

def analyze(v,t,epsilon):
    def pairs(n):
        a=words(v,n,2*epsilon)
        b=words(t,n,2*epsilon)
        inc=dec=same=0
        both=None
        for x in a:
            for y in b:
                ne=x^y
                if not ne&x:inc+=1
                if not ne&y:dec+=1
                if not ne:same+=1
                if not ne&x or not ne&y:both=(x,y)
        return [same,inc,dec]
    for j,name in enumerate(('constant','nondecreasing','nonincreasing')):
        lo,hi=1,2
        while pairs(hi)[j]:
            lo=hi
            hi*=2
            req(hi<3000,'bracket')
        while hi-lo>1:
            c=(lo+hi)//2
            if pairs(c)[j]:lo=c
            else:hi=c
        u,z=pairs(lo),pairs(hi)
        req(u[j]>0 and not z[j],'run lengths')
        print('max',name,'step count',lo,'attainable pairs',u[j],'next',z[j])
    return

def box(a,b,e):
    left=(a-2*e)*(b-2*e)
    right=(a+2*e)*(b+2*e)
    return I(left.lo,right.hi)

def long_patterns(rates,e):
    # Unimodular fractions bracketing the four slopes.
    rows=[(963313,330365994,4439426,1522491011),
          (30932547,550690160,64424818,1146950923),
          (165743029,367958937,297236281,659881424),
          (40413325,89693288,531928523,1180561565)]
    stop=600000000
    for t,(p,q,r,s) in zip(rates,rows):
        req(abs(p*s-q*r)==1 and q<=stop<s,'unimodular bracket')
        a,b=q*t-p,s*t-r
        req((a*b).hi<0,'opposite residues')
        bound=a if a.lo>0 else -a
        req(bound.lo>(2*e).hi,'all cells reached')
        print('long patterns',q,s,'short side',display(bound,17))
    print('PASS all products of four words to length',stop,'count at limit',(stop+1)**4)

def all_checks(rates):
    h,w,l,t=rates
    e=rectangle(rates[2:],STEPS2)
    e4=rectangle(rates,STEPS4)
    req(e.hi*10**17<6*ONE and e4.hi*10**10<4*ONE,'translation bound')
    print('rate decrease',display(box(l,1-t,e),18))
    print('rate increase',display(box(1-l,t,e),18))
    print('rate unchanged',display(box(1-l,1-t,e)+box(l,t,e),18))
    print('joint rate error bound',display(8*e4,18))
    analyze(l,t,e)
    for n in (500,1000,10000):
        widths=[]
        for r in rates:
            w=words(r,n,2*e4)
            widths.append(min((r-l).lo for l,r in w.values()))
        print('length',n,'all products', (n+1)**4,'min side',display(I(min(widths)),13))
    long_patterns(rates,e4)
    print('PASS rotation boxes and finite patterns')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--saved',action='store_true',help='sample using the saved slopes')
    args=ap.parse_args()
    if args.saved:
        from pathlib import Path
        t=Path(__file__).resolve().parents[1]/'results'/'locations.log'
        rows=t.read_text().splitlines()[-5:-1]
        rates=[rng(s.split()[1][1:-1],s.split()[2][:-1]) for s in rows]
    else:
        from locations import locations
        rates=locations()
    all_checks(rates)
