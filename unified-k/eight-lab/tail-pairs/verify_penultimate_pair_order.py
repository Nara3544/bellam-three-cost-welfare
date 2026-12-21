from fractions import Fraction as Q
from math import prod
from random import Random
rng=Random(2309)
def tail(a,r,j,s):
 G=H=0
 for i,b in enumerate(a[:j]):
   z=b*prod(1-ak for ak in a[i+1:j])*(1-s);g=b-z;D=r+sum(a[:i])+z;w=g/D
   gt,ht=tail(a,r,i,z);G+=g+w*gt;H+=w*(1+ht)
 return G,H
def n(a,r,D,t):
 Q=r+sum(a)+t
 total=Q-D
 for j,b in enumerate(a):
    y=b*prod(1-u for u in a[j+1:])*(1-t)
    total+=(b-y)*n(a[:j],r,D,y)
 return total/Q
def run(a,u,v,w,r,K):
 zall=a+(u,v,w);rall=a+(v,u,w)
 q=prod(1-z for z in zall);d=(1+r)*(1/q-1)-sum(zall);D=d/K
 assert 0<D<=r
 e=r+sum(a);s=u+v-u*v;zv=v*(1-u);zu=u*(1-v)
 G,H=tail(zall,r,len(zall),Q(1));GG,HH=tail(rall,r,len(rall),Q(1))
 dS=(GG-G)-D*(HH-H)
 N0=n(a,r,D,Q(0));U=n(a,r,D,u);V=n(a,r,D,v)
 proper=n(a,r,D,s)+u*v*(1+n(a,r,D,zu)-n(a,r,D,s))/(e+u+v)
 assert n(a+(u,v),r,D,Q(0))==proper
 Hswap=(V-N0)/v-(U-N0)/u-w*(n(a,r,D,zu)-n(a,r,D,zv))/(e+u+v)
 assert dS==u*v*Hswap>0, (a,u,v,w,r,float(dS))
 nfinal=n(a,r,D,u)
 assert n(a+(u,v),r,D,Q(0)) == n(a+(u,),r,D,v)
 wflow=(n(a,r,D,zu)-n(a,r,D,zv))/(e+u+v)
 direct=(V-N0)/v-(U-N0)/u
 assert direct>wflow*Q(49,100)>=wflow*w
 return dS
for m in range(0,7):
 for i in range(20):
    a=tuple(Q(rng.randrange(2,12),100) for _ in range(m))
    u=Q(rng.randrange(11,17),100);v=Q(rng.randrange(3,11),100);w=Q(rng.randrange(8,31),100)
    r=Q(rng.randrange(29,65),100)
    run(a,u,v,w,r,Q(91,20))
 print(m,"PASS",flush=True)
# Full 8-cost diagonal comparisons frozen at original own odds near known candidate
np=0
for i in range(24):
    a=tuple(Q(t,1000) for t in (47,61,70,75))
    u=Q(rng.randrange(80,100),1000);v=Q(rng.randrange(65,80),1000);w=Q(rng.randrange(83,97),1000)
    r=Q(rng.randrange(86,95),1000)
    zall=a+(u,v,w);q=prod(1-z for z in zall);G,H=tail(zall,r,len(zall),Q(1));d=(1+r)*(1/q-1)-sum(zall)
    K=((1+r)/q+d*H)/G
    if K>Q(91,20):continue
    if d/K>r:continue
    run(a,u,v,w,r,K)
    np+=1
assert np>=12
print("PASS",140+np,"total exact comparisons (",np,"at own odds )")
