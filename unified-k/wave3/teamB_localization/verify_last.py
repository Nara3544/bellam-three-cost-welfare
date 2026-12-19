from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
K=Q(91,20)

@lru_cache(None)
def exponential(x):
    return sum(x**i/factorial(i) for i in range(7))

@lru_cache(None)
def logarithm(a,r):
    y=a/(a+2*r)
    return 2*sum(y**i/i for i in range(1,24,2))

def check(box):
    (a,A),(b,B),(r,R)=box
    if b>A or b>=1:return True
    inv=max(exponential(a),exponential(max(a-b,Q(0)))/(1-b))
    if (1+r)*(inv-1)-A>K*R:return True
    H=logarithm(a,R)
    n=max((1+r)*inv/A,(1+H)*(1+r)*inv/(1-b)-H)
    return (1+r)*n+(r+max(0,a-B))*H>K

todo=[((Q(0),Q(9,5)),(Q(0),Q(1)),(Q(0),Q(1)))]
count=0
while todo:
    box=todo.pop()
    count+=1
    if check(box):continue
    i=max(range(3),key=lambda i:(box[i][1]-box[i][0])*(4 if i==2 else 1))
    a,b=box[i]
    if b-a<Q(1,10000):raise ValueError(box)
    x=(a+b)/2
    for span in [(a,x),(x,b)]:
        todo.append(box[:i]+(span,)+box[i+1:])
print('PASS',count)
