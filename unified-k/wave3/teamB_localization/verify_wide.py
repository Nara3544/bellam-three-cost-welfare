from fractions import Fraction as Q
from math import factorial
K=Q(91,20)

def check(box, gap):
    (b,B),(t,T),(u,U)=box
    if t+u>1:return True
    # C >= exp(B*(1-T))/(1-B*T)-1 at actual parameters
    if b*t>=1:return True
    # (C-B)/B^2 >= sum_{n>=2} B^(n-2) sum T^j (1-T)^(n-j)/(n-j)!
    e=sum(b**(n-2)*sum(t**j*(1-t)**(n-j)/factorial(n-j)
                      for j in range(n+1)) for n in range(2,9))
    c=b+b*b*e
    if c>=K:return True
    r=e/(K-c) # r_actual >= B^2*r
    low=max(Q(0),gap-Q(1,40)) if gap>Q(1,10) else Q(0)
    if low>0 and b>Q(17,100)/(1-gap):
        offset=low*(b-Q(17,100)/(1-gap))
        r=max(r,(e+offset/B**2)/(K-c+low*Q(17,100)/(1-gap)))
    l=B*(1-t-u)
    h=sum((-l)**i/factorial(i) for i in range(10))
    if h<=0:raise ArithmeticError("Taylor lower bound")
    if gap and B<=Q(26,100):return True
    if gap and not b:return False
    w=(u+t*h)*(1-gap)
    v=b*r+w
    if v<=0:return False
    # normalized bound B^2(1-t^2)/2 * (r_actual+B)*BT * [1/D^2 + bpre*(D-r_actual)/(r_actual D^2)]
    # use bpre/r_actual/D + 1/D^2
    extra=gap/b if gap else Q(0)
    factor=min(1-t*t+2*extra,2*extra+(1-gap)*(1-b/3+b*b/12)) if gap else 1-t*t
    frac=(b*r+t)*h*(1-gap)/((1-h+gap)*(1+b*r+extra))
    return max(0,1-frac)*factor*T*B*B*(1+b*r+extra)*(1/v**2 + U/(r*v)) < 2

def verify(gap):
    todo=[((Q(0),Q(9,5)),(Q(0),Q(1)),(Q(0),Q(1)))]
    count=0
    while todo:
        box=todo.pop()
        count+=1
        if check(box,gap):continue
        i=max(range(3),key=lambda i:box[i][1]-box[i][0])
        a,b=box[i]
        if b-a<Q(1,10000):raise ValueError(box)
        x=(a+b)/2
        for span in [(a,x),(x,b)]:
            todo.append(box[:i]+(span,)+box[i+1:])
    print('PASS',gap,count)

if __name__=='__main__':
    for g in [Q(1,10),Q(1,8),Q(3,20)]: verify(g)
