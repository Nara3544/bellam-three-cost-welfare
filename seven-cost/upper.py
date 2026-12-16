"""An explicit rational seven-cost witness, complete reserve enumeration."""
from fractions import Fraction as Q
K=Q(462573,100000)
a=[None]+[Q(i,10**8) for i in [5630307,7157420,8265670,9060784,9686575,10241737]]
x=Q(91332648,10**8)
P=[Q(1)]
for h in a[1:]:P.append(P[-1]*(1-h))
q=P[-1]
c=[Q(0)]+[1-P[i]*x for i in range(1,7)]
f=[q]+[q*a[i]/P[i] for i in range(1,7)]
M=sum(u*v for u,v in zip(c,f))
def E(v):return sum(w*max(0,v-p) for w,p in zip(f,c))
nodes=[(Q(1),Q(1))]
for v,w in nodes:
 for i in range(1,7):
  if c[i]<v:
   u=c[i]-a[i]*(v-c[i])/(1-a[i])
   assert 0<u<v and E(u)>0
   nodes.append((u,w*f[i]*(v-c[i])/E(u)))
assert len(nodes)==len(set(v for v,_ in nodes))==33
def loss(v,r):
 # Compare all feasible price steps and opt-out; key breaks ties toward
 # smaller gain (for a fixed v every positive-profit candidate has positive gain).
 best=max([(Q(0),Q(0))]+[((v-max(r,p))*sum(f[:i+1]),-sum(f[j]*(v-c[j]) for j in range(i+1)))
   for i,p in enumerate(c) if max(r,p)<v and (i==6 or r<c[i+1])])
 return E(v)+best[1]
cuts={*c}
for v,_ in nodes:
 cuts.add(v)
 for j in range(1,7):
  if c[j]<v:
   for l in range(j):
    p=v-(v-c[j])*sum(f[:j+1])/sum(f[:l+1])
    if c[l]<=p<c[l+1]:cuts.add(p)
cuts=sorted(cuts)
probes=cuts+[(u+v)/2 for u,v in zip(cuts,cuts[1:])]+[max(cuts)+1]
D=sum(w*(M+E(v)) for v,w in nodes)
L=min(sum(w*loss(v,r) for v,w in nodes) for r in probes)
assert (D-L)<K*L
assert Q(82224527686,10**11)<(D-L)/D<Q(82224527687,10**11)
print("PASS upper",len(nodes),"buyer values",len(cuts),"cuts",len(probes),"probes")
