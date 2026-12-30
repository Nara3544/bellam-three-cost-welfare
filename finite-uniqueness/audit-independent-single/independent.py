from decimal import Decimal as D,getcontext
from math import prod
getcontext().prec=74
h=D('1e-17')
def T(x,K):
 r,*a=x
 q=[r]
 for b in a:q.append(q[-1]+b)
 d=(1+r)/prod(1-b for b in a)-1-q[-1]
 # propagate terminal weights backwards instead of differentiating rows
 terms=[(D(1),D(1))]
 total=1+q[-1]
 for i in reversed(range(len(a))):
  tmp=[]
  for t,w in terms:
   b=a[i]*(1-t)
   tmp.append((t+b,w))
   if t:
    total-=w*t*a[i]*K
    tmp.append((b,w*t*a[i]/(q[i]+b)))
  terms=tmp
 return total+d*sum(w for t,w in terms)
def odds(x):
 a=T(x,0)
 return a/(a-T(x,1))
def deriv(x,f):
 n=len(x)
 def move(i,s):return [a+(h*s if j==i else 0) for j,a in enumerate(x)]
 c=f(x)
 u=[f(move(i,1)) for i in range(n)]
 v=[f(move(i,-1)) for i in range(n)]
 g=[(a-b)/(2*h) for a,b in zip(u,v)]
 H=[[D(0)]*n for _ in x]
 for i in range(n):
  H[i][i]=(u[i]+v[i]-2*c)/h**2
  for j in range(i):
   y=move(i,1);y[j]+=h
   z=move(i,-1);z[j]-=h
   H[i][j]=H[j][i]=(f(y)+f(z)-u[i]-v[i]-u[j]-v[j]+2*c)/(2*h**2)
 return g,H
def solve(H,g):
 n=len(g);p=[]
 for i in range(n):
  p.append(H[i][i])
  for j in range(i+1,n):
   w=H[j][i]/H[i][i]
   for k in range(i,n):H[j][k]-=w*H[i][k]
   g[j]-=w*g[i]
 for i in reversed(range(n)):
  g[i]=(g[i]-sum(H[i][j]*g[j] for j in range(i+1,n)))/H[i][i]
 return g,min(p)
for m in range(1,10):
 x=[D('.068')+D('.151')/(m+D('.3'))]+[(D('.573')-D('.453')/(m+D('.8')))*(D('.6')+D('.8')*(2*i+1)/(2*m))/m for i in range(m)]
 for it in range(12):
  g,H=deriv(x,odds)
  if max(map(abs,g))<D('1e-27'):break
  dx,_=solve(H,g)
  x=[a-b for a,b in zip(x,dx)]
 K=odds(x); G=T(x,0)-T(x,1)
 g,H=deriv(x,lambda y:T(y,K))
 res=max(map(abs,g)); assert res<D('1e-25')
 for i in range(m+1):
  for j in range(m+1):H[i][j]-=(D('1.5')*G if m<7 else 1)*(1+(i==j))
 _,pivot=solve(H,g);assert pivot>0
 print(m,'K',K,'res',float(res),'pivot',float(pivot),'x',*[float(a) for a in x],flush=True)
