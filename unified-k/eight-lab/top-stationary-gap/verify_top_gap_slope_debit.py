from fractions import Fraction as Q
from math import factorial
K=Q(91,20)

LIMIT=Q(41,50)

def check(box):
    # A physical selected hazard is at most .3; b,t are lower endpoints.
    (b,B),(t,T),(u,U)=box
    if t+u>1:return True
    if b*t>Q(3,10) or B*T < Q(7,800):return True
    if u==0 and U>0 and B*U<Q(7,800):
        U=0
    elif u>0 and B*U<Q(7,800):return True
    # Lower inverse-survival excess, using monotonicity in B and t.
    e=sum(b**(n-2)*sum(t**j*(1-t)**(n-j)/factorial(n-j)
                      for j in range(n+1)) for n in range(2,9))
    c=b+b*b*e
    if c>=K:return True
    r=e/(K-c) # r_actual >= B^2*r
    l=B*(1-t-u)
    h=sum((-l)**i/factorial(i) for i in range(10))
    if h<=0:raise ArithmeticError("Taylor lower bound")
    v=b*r+u+t*h
    if v<=0:return False
    # At most five hazards other than the selected one. Use one grouped
    # Cauchy bound, so no rank-dependent earlier/later sum is needed.
    wt=1-t*t-(1-T)**2/5
    return wt*T*B*B*(1+b*r)*(1/v**2 + U/(r*v)) < 2*LIMIT

def verify():
    todo=[((Q(1,8),Q(7,8)),(Q(0),Q(1)),(Q(0),Q(1)))]
    count=0
    while todo:
        box=todo.pop()
        count+=1
        if check(box):continue
        i=max(range(3),key=lambda i:box[i][1]-box[i][0])
        a,b=box[i]
        if b-a<Q(1,10000):raise ValueError(box)
        x=(a+b)/2
        for span in [(a,x),(x,b)]:
            todo.append(box[:i]+(span,)+box[i+1:])
    if count!=15063:raise RuntimeError(count)
    print('PASS normalized slope debit below 41/50 in',count,'boxes')
if __name__=='__main__':
    verify()

