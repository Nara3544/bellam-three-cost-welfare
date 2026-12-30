from fractions import Fraction as Q
from itertools import accumulate
from math import prod
for m in range(1,9):
 a=[Q((i*5+3)%9+1,41) for i in range(m)]
 P=[Q(1)]+list(accumulate([1-x for x in a],lambda x,y:x*y))
 F=[P[-1]/p for p in P]
 c=[Q(0)]+[1-Q(7,8)*p for p in P[1:]]
 f=[F[0]]+[y-x for x,y in zip(F,F[1:])]
 E=lambda v: sum(p*max(0,v-x) for p,x in zip(f,c))
 tree={Q(1):Q(1)}
 stack=[Q(1)]
 while stack:
  v=stack.pop()
  for i in range(1,m+1):
   if c[i]>=v:break
   t=c[i]-f[i]*(v-c[i])/F[i-1]
   assert t not in tree
   tree[t]=tree[v]*f[i]*(v-c[i])/E(t)
   stack.append(t)
 assert len(tree)==1+2**(m-1)
 L=sum(w*E(v) for v,w in tree.items() if v<1)
 def loss(v,R):
  offers=[(0,0)]
  for p in {R,*c}:
   if p>=R:
    q=sum(y for x,y in zip(c,f) if x<=p)
    offers.append(((v-p)*q,(v-p)*q+E(p)))
  top=max(x for x,y in offers)
  gains=[y for x,y in offers if x==top]
  return E(v)-min(gains),E(v)-max(gains)
 knots=sorted(set(c)|set(tree)|{Q(2)})
 grid=knots+[(x+y)/2 for x,y in zip(knots,knots[1:])]
 best=[L]*5
 for R in grid:
  if R>=1:continue
  losses=[(w,*loss(v,R)) for v,w in tree.items()]
  lo=sum(w*x for w,x,y in losses)
  hi=sum(w*y for w,x,y in losses)
  assert lo==L+tree.get(R,0)*E(R)
  for j in range(5):best[j]=min(best[j],lo+Q(j,4)*(hi-lo))
 for j in range(5):
  rho=Q(j,4)
  assert L-best[j]==P[-1]*Q(7,8)*(rho*sum(a[1:])+max(0,2*rho-1)*a[0])
 print(m+1,len(tree),len(grid),'OK',flush=True)
