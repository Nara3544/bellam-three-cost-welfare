"""Exact-rational exclusion of a low buyer moment >= 1."""
from fractions import Fraction as F
from math import factorial
K=F(91,20)

def floor(x):
    return F(int(x*10**6),10**6)

def check(box):
    (z,Z),(s,S)=box
    x=1-s
    if x<=0:return True
    r=z/x
    if r>=4:return True
    C=sum(r**i/factorial(i) for i in range(9))
    H=z
    for _ in range(10):
        C=max(C,1+(1+s*H)/x)
        if C>min((1+K)*Z,1+Z+K*S):return True
        y=C*(1+H)/(K+1+H)
        if y>x or y>=1:return True
        u=floor(z/(z+2*(1-y)))
        H=max(H,floor(2*sum(u**j/j for j in range(1,16,2))))
    return False

todo=[((F(0),F(1)),(F(0),F(1)))]
n=0
while todo:
    box=todo.pop()
    n+=1
    if check(box):continue
    i=max(range(2),key=lambda j:box[j][1]-box[j][0])
    a,b=box[i]
    if b-a<F(1,100000):raise ValueError(box)
    m=(a+b)/2
    for span in ((a,m),(m,b)):
        todo.append(box[:i]+(span,)+box[i+1:])
print("PASS",n)
