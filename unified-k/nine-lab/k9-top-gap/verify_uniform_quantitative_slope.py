from fractions import Fraction as Q
from math import factorial
K=Q(91,20)


def check(box,M):
    (b,B),(t,T),(u,U)=box
    if t+u>1 or b*t>=1:return True
    e=sum(b**(n-2)*sum(t**j*(1-t)**(n-j)/factorial(n-j)
                      for j in range(n+1)) for n in range(2,9))
    c=b+b*b*e
    if c>=K:return True
    r=e/(K-c)
    l=B*(1-t-u)
    h=sum((-l)**i/factorial(i) for i in range(10))
    if h<=0:raise ArithmeticError("Taylor lower")
    if (1-t*t)*(B*(1+B*r)/(4*r*h)+B*B*T*(1+B*r)/r) < 2*M:return True
    v=b*r+u+t*h
    if v<=0:return False
    return (1-t*t)*T*B*B*(1+b*r)*(1/v**2 + U/(r*v)) < 2*M
def verify(M):
    todo=[((Q(0),Q(9,5)),(Q(0),Q(1)),(Q(0),Q(1)))]
    count=0
    while todo:
        box=todo.pop()
        count+=1
        if check(box,M):continue
        i=max(range(3),key=lambda i:box[i][1]-box[i][0])
        a,b=box[i]
        if b-a<Q(1,100000):raise ValueError(box)
        x=(a+b)/2
        for span in [(a,x),(x,b)]:
            todo.append(box[:i]+(span,)+box[i+1:])
    print('PASS',M,count,flush=True)
    return count
if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions disabled')
    n=verify(Q(19,20))
    if n!=26659: raise RuntimeError('deterministic counts')
