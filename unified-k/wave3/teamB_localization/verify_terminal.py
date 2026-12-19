from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
K=Q(91,20)

@lru_cache(None)
def exponential(z):
    return sum(z**i/factorial(i) for i in range(9))

@lru_cache(None)
def logarithm(z,r):
    y=z/(z+2*r)
    return 2*sum(y**i/i for i in range(1,52,2))

def check(box):
    (z,Z),(x,X),(b,B)=box
    if not X or b>=1 or b*x>Z:return True
    H=logarithm(z,1-x)
    inv=exponential(z)
    n=max(inv/Z,(1+H)*inv/X/(1-b)-H)
    return n+(1-X+max(0,z-B*X))*H>K*X

todo=[((Q(0),Q(4)),(Q(0),Q(1)),(Q(0),Q(1)))]
count=0
while todo:
    box=todo.pop()
    count+=1
    if check(box):continue
    i=max(range(3),key=lambda i:(box[i][1]-box[i][0])*(4 if i==1 else 1))
    a,b=box[i]
    if b-a<Q(1,100000):raise ValueError(box)
    x=(a+b)/2
    for span in [(a,x),(x,b)]:
        todo.append(box[:i]+(span,)+box[i+1:])
print('PASS',count)
