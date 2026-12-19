from fractions import Fraction as F
from verify_inactive_mass import bounds
B=1+F(501,124)
def reject(t,T,s,S):
    C=bounds(t)[0]
    y=C/(S+B-1)
    A=1-y
    r=(1+4/S)/B
    tau=r/(2-r)
    j=2*tau*(1+tau**2/3+tau**4/5)
    budget=T-max(0,C*(s/(s+B-1)-1/B)-1)/A
    if budget<=j:return True
    return C+B*budget*j/(budget-j)>F(143,100)*(B-C)
todo=[(F(9,40),F(11,10),F(24),F(30))]
n=0
while todo:
    t,T,s,S=todo.pop();n+=1
    if reject(t,T,s,S):continue
    if max(T-t,S-s)<F(1,100000):raise ValueError((t,T,s,S))
    if 64*(T-t)>S-s:
        m=(t+T)/2;todo.extend([(t,m,s,S),(m,T,s,S)])
    else:
        m=(s+S)/2;todo.extend([(t,T,s,m),(t,T,m,S)])
print('PASS band mass',n)
