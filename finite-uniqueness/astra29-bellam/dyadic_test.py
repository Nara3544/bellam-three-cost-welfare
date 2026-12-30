"""Exact rational tests of the dyadic comparators and their interval products."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import random,os,subprocess,struct,tempfile
from dyadic import edit,base

def val(v):
    return struct.unpack('>d',v.to_bytes(8,'big'))[0]
def sign(q):return int(q>0)-int(q<0)
def tests(folder):
    edit(folder)
    subprocess.run(['./compile.sh','dyadic_test.cpp','-o','checkdy'],cwd=folder,check=True)
    rng=random.Random(192390)
    limit=(2047<<52)-1
    def some():
        return rng.randrange(2)<<63 | rng.randint(0,limit)
    basebits=[0,1,2,3,(1<<52)-1,1<<52,(1<<52)+1,(1023<<52)-1,1023<<52,
              (1023<<52)+1,(1024<<52)-1,1024<<52,limit-1,limit]
    bits=basebits+[v|(1<<63) for v in basebits]
    cases=[(a,b,c,rng.choice(bits)) for a,b,c in product(bits,repeat=3)]
    for _ in range(12000):
        a,b,c,d=[some() for j in range(4)]
        cases.append((a,b,c,d))
        signbit=rng.randrange(2)<<63
        x=a&limit
        # Valid exponents with separations around the two shift cutoffs.
        i=rng.randint(80,1950)
        x=i<<52|rng.getrandbits(52)
        y=(i-rng.choice([0,1,52,53,54,63,64,69,70,71,72]))<<52|rng.getrandbits(52)
        cases.append((x|signbit,y|(rng.randrange(2)<<63),(x+rng.choice([-1,0,1]))|signbit,d))
    data=''.join('%x %x %x %x\n'%z for z in cases)
    proc=subprocess.run(['./checkdy'],cwd=folder,input=data,text=True,stdout=subprocess.PIPE,check=True)
    rows=proc.stdout.splitlines()
    assert len(rows)==len(cases)
    intervals=0
    for case,row in zip(cases,rows):
        x,y,z,w=map(lambda v:F(val(v)),case)
        a,b,*fields=row.split()
        assert int(a)==sign(x+y-z) and int(b)==sign(x*y-z)
        if fields:
            assert len(fields)==8
            p,q=sorted([x,y]);s,t=sorted([z,w])
            ls=[p*s,p*t,q*s,q*t]
            bounds=[(p+s,q+t),(p-t,q-s),(min(ls),max(ls)),(0 if p<=0<=q else min(p*p,q*q),max(p*p,q*q))]
            for i,(l,h) in enumerate(bounds):
                assert F(float.fromhex(fields[2*i]))<=l<=h<=F(float.fromhex(fields[2*i+1]))
                intervals+=1
    print("PASS rational comparisons",len(cases),"sums and products",intervals,"intervals")
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    work=base/'scratch'
    work.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work,prefix='dytest-') as name:
        tests(Path(name))
