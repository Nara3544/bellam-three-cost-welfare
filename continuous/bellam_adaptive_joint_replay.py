
import numpy as np
from scipy.optimize import linprog
from math import log,exp,log1p
from fractions import Fraction as Q
from mpmath import iv
# exact input conversions only; floating solver search is untrusted.
iv.dps=30
def FI(q):
 q=Q(q)
 return iv.mpf(q.numerator)/iv.mpf(q.denominator)
def qmin(gap,top):
 l,h=0.,float(top)
 for _ in range(65):
  i=(l+h)/2
  if i>0 and i*(1+log(float(top)/i))<=float(gap):l=i
  else:h=i
 return Q(max(1e-40,l*(1-1e-8))).limit_denominator(10**17)

def data_for(a1,a2,lev,w,xs):
 act=[i for i in range(len(lev)-1,-1,-1) if lev[i]>a2]
 e=[1/lev[i]-1 for i in act]
 L=[max([Q(0)]+[u for s,u,v in xs if lev[i]<=s]) for i in act]
 U=[min([Q(1)]+[v for s,u,v in xs if lev[i]>=s]) for i in act]
 mixed=sum(w[i] if lev[i]<=a1 else w[i]/lev[i] for i in range(len(w)) if lev[i]<=a1 or lev[i]>=a2)
 return act,mixed,(len(act),e,L,U,a1,a2)
def Hs(s):
 assert 0<=s<=1
 return (0 if s==0 else -FI(s)*iv.log(FI(s)))+(0 if s==1 else -FI(1-s)*iv.log(FI(1-s)))
def hfloat(s):
 s=float(s)
 return (0 if s==0 else -s*log(s))+(0 if s==1 else -(1-s)*log1p(-s))
def row(kind,i,params,data,approx=False):
 n,e,L,U,a1,a2=data
 obj=2*n
 if kind==0:return ((n+i,1),(i,-1)),0
 if kind==1:return ((i,1),(n+i,-1)),(-log(float(L[i])) if approx else -iv.log(FI(L[i])))
 if kind==2:return ((n+i+1,1),(n+i,-1)),0
 if kind==3:return ((n+i,1),(i,-1),(n+i+1,-1),(i+1,1)),0
 if kind==4:
  t,s=params
  assert t>0 and 0<=s<=1
  de=e[i+1]-e[i]
  co=((n+i,-1+1/t),(i,-1/t),(n+i+1,s-1/t),(i+1,1/t),(obj,1-s))
  if approx:
   g=float(1-s)*log(float(de))+hfloat(s)
   return co,log(float(t))+float(1/t-1)-g
  g=FI(1-s)*iv.log(FI(de))+Hs(s)
  return co,iv.log(FI(t))+FI(1/t-1)-g
 if kind==5:
  d,=params
  assert d>=0 and U[i+1]>0
  de=e[i+1]-e[i]
  co=((i,-1-d),(i+1,d),(obj,1))
  if approx:
   t=float(d)
   return co,-log1p(t)-(0 if d==0 else t*log1p(1/t))-log(float(de/U[i+1]))
  return co,-iv.log(FI(1+d))-(0 if d==0 else FI(d)*iv.log(FI(1+1/d)))-iv.log(FI(de/U[i+1]))
 if kind==6:
  t,s=params
  assert t>0 and a2*(1+e[i])<1
  co=((n+i,-1+1/t),(i,-1/t),(obj,s))
  if approx:
   g=min(log1p(-float(a*(1+e[i])))-float(s)*log(float(a)) for a in (a1,a2))
   return co,log(float(t))+float(1/t-1)-g
  g=min((iv.log(FI(1-a*(1+e[i])))-FI(s)*iv.log(FI(a))).a for a in (a1,a2))
  return co,iv.log(FI(t))+FI(1/t-1)-g
 if kind==7:
  u,=params
  assert 0<=u<=1 and e[i]>0
  co=((i,1),(n+i,-u),(obj,u))
  if approx:return co,-float(u)*log(float(e[i]))-hfloat(u)
  return co,-FI(u)*iv.log(FI(e[i]))-Hs(u)
 if kind==8:
  k,=params
  assert k>=0 and U[i]>0 and e[i]>0
  co=((i,1),(obj,k))
  if approx:
   v=float(k)
   return co,-log1p(v)-(0 if k==0 else v*log1p(1/v))-v*log(float(e[i]/U[i]))
  return co,-iv.log(FI(1+k))-(0 if k==0 else FI(k)*iv.log(FI(1+1/k)))-FI(k)*iv.log(FI(e[i]/U[i]))
 raise ValueError(kind)
def boxes(data):
 n,e,L,U,a1,a2=data
 gaps=[1-a2*(1+ei) for ei in e]
 out=[]
 for gap in gaps:
  q=qmin(gap,1)
  if q<=0:q=Q(1,10**40)
  assert (FI(q)*(1-iv.log(FI(q)))).b<=FI(gap).a
  out.append(q)
 return gaps+out+[a1],[1-a1*e[i]/U[i] for i in range(n)]+[Q(1)]*n+[a2]

def check_entry(lev,w,xs,cert):
 a1,a2=Q(cert[0]),Q(cert[1])
 act,base,data=data_for(a1,a2,lev,w,xs)
 n=data[0]
 if n==0:return FI(a1*base).a
 lo,hi=boxes(data)
 if any(x>y for x,y in zip(lo,hi)):return FI(1).a
 assert cert[2] is not None
 raw,objs,ys=cert[2:]
 assert len(objs)==n+1 and len(raw)==len(ys)
 c0=iv.mpf(0);g=[iv.mpf(0) for i in range(n*2+1)]
 for j,th in enumerate([w[i] for i in act]+[base]):
  u=FI(objs[j]);s=FI(th)*iv.exp(u)
  g[n+j]=s;c0+=s*(1-u)
 by=iv.mpf(0)
 for data1,y in zip(raw,ys):
  kind,i,pa=data1
  assert 0<=i<n
  if kind in (2,3,4,5):assert i+1<n
  y=Q(y);assert y>=0
  co,rt=row(kind,i,tuple(map(Q,pa)),data)
  Y=FI(y)
  for j,k in co:g[j]+=Y*FI(k)
  by+=Y*(FI(rt) if not hasattr(rt,"a") else rt)
 tot=c0-by
 for i,a in enumerate(g):
  tot+=min((a*iv.log(FI(lo[i]))).a,(a*iv.log(FI(hi[i]))).a)
 return tot.a
def RF(t,den=10**7):return Q(float(t)).limit_denominator(den)
def gen(lev,w,xs,a1,a2,maxit=7):
 act,base,data=data_for(a1,a2,lev,w,xs)
 n,e,L,U,a1,a2=data
 if n==0:return [str(a1),str(a2),[],[],[]]
 lo,hi=boxes(data)
 if any(x>y for x,y in zip(lo,hi)):return [str(a1),str(a2),None]
 box=list(zip(np.log(np.array(lo,float)),np.log(np.array(hi,float))))
 rows=[]; rhs=[]; kinds=[]; pars=[]
 def push(kind,i,pa=()):
  co,rt=row(kind,i,pa,data,approx=True)
  z=np.zeros(2*n+1)
  for j,a in co:z[j]+=float(a)
  rows.append(z);rhs.append(float(rt));kinds.append((kind,i));pars.append(pa)
 for i in range(n):
  push(0,i)
  if L[i]>0:push(1,i)
  if i+1<n:push(2,i);push(3,i)
 xl,xh=box[-1]
 x=np.r_[np.linspace(max(box[0][0],min(t for s,t in box[:n])),min(t for s,t in box[:n])-.7,n),np.asarray([s for s,t in box[n:-1]])+.25,(xl+xh)/2]
 th=np.array([w[j] for j in act]+[base],float)
 slopes=[RF((log1p(-float(a2*(1+ei)))-log1p(-float(a1*(1+ei))))/(xh-xl)) for ei in e]
 efloat=np.array(e,float)
 best=None
 for it in range(maxit):
  for i in range(n):
   if i+1<n:
    t=RF(np.clip(1+x[n+i+1]-x[i+1]-x[n+i]+x[i],.002,90))
    s=RF(1/(1+float(e[i+1]-e[i])*np.exp(x[-1]-x[n+i+1])))
    push(4,i,(t,s))
    if U[i+1]<1:
      d=RF(1/np.expm1(max(.002,x[i]-x[i+1])))
      push(5,i,(d,))
   t=RF(np.clip(1+x[i]-x[n+i],.002,90))
   push(6,i,(t,slopes[i]))
   if e[i]>0:
    h=efloat[i]*np.exp(x[-1]-x[n+i]);u=RF(h/(1+h))
    push(7,i,(u,))
    z=min(.9999,efloat[i]/float(U[i])*np.exp(x[-1]))
    k=RF(z/(1-z))
    push(8,i,(k,))
  c=np.r_[np.zeros(n),th*np.exp(x[n:])]
  t=linprog(c,A_ub=rows,b_ub=rhs,bounds=box,method="highs")
  if not t.success:return None
  ys=(-t.ineqlin.marginals).clip(0.)
  d0=np.sum(c[n:]*(1-x[n:]))+t.fun
  if best is None or d0>best[0]:
   yy=[RF(v,10**13) for v in ys]
   keep=[i for i,a in enumerate(yy) if a]
   recs=[[kinds[k][0],kinds[k][1],list(map(str,pars[k]))] for k in keep]
   ys0=[str(yy[k]) for k in keep]
   z=[str(RF(u,10**12)) for u in x[n:]]
   best=(d0,[str(a1),str(a2),recs,z,ys0])
  if np.max(np.abs(t.x-x))<1e-5:break
  x=t.x
 return best[1]

def optimize_one_cert(arg,target=Q(787,1000)):
 i,l,r,l1,r1,ww=arg
 lev=list(map(Q,PAPER["levels"]));w=list(map(Q,ww))
 xs=[[Q(4,5),Q(l),Q(r)]]
 if l1 is not None:xs.append([Q(11,20),Q(l1),Q(r1)])
 intervals=[];replays=[]
 def rec(a,b,d=0):
  if b<=Q(2,100):
   assert min(lev)>=Q(1,10)
   # Bellam one-reserve bound at buyer level ale.02 gives y0>=.80:
   # kappa>=0, 1-a-kappa >= .8, but use e_i <=9 and improvement kappa coefficient.
   # τ(.8) >= (1−a)/(1−ln .8)> .8 if a<.0215.
   assert (FI(1-b)/(1-iv.log(FI(Q(4,5))))).a>FI(Q(4,5)).b
   intervals.append([str(a),str(b),"pointwise-.8"]);replays.append(.8);return
  cert=gen(lev,w,xs,a,b,maxit=3 if d<4 else (5 if d<8 else 9))
  if cert is not None:
   z=check_entry(lev,w,xs,cert)
   if z>=FI(target).b:
    intervals.append(cert);replays.append(float(z))
    return
  assert d<14,(arg[:5],float(a),float(b),None if cert is None else z)
  c=(a+b)/2
  rec(a,c,d+1);rec(c,b,d+1)
 limits=sorted(set([Q(0),Q(2,100),Q(1)]+lev))
 for a,b in zip(limits,limits[1:]):
  rec(a,b)
 print("PASS",arg[:5],len(intervals),min(replays),flush=True)
 return {"class":arg,"proof":intervals}

def replay(data, target=Q(787,1000), workers=1):
 if not __debug__: raise RuntimeError("Run without -O.")
 # A complete exact proof may be generated reproducibly from these immutable rational
 # mixtures. Any output of gen() is accepted only by check_entry() and the partition check.
 global PAPER
 PAPER={"levels":data["levels"]}
 lev=list(map(Q,data["levels"]))
 assert Q(0)<min(lev) and max(lev)<1
 assert sorted(set(lev))==lev
 groups={}
 for i,lo,hi,lo2,hi2,w in data["classes"]:
  if i not in groups:groups[i]=(Q(lo),Q(hi),[])
  assert groups[i][:2]==(Q(lo),Q(hi))
  assert len(w)==len(lev) and all(type(v)==int and v>=0 for v in w)
  assert sum(w)==data["w_den"]
  groups[i][2].append((lo2,hi2,w))
 hi=Q(0)
 for lo,hi0,classes in sorted(groups.values()):
  assert lo==hi and lo<hi0<=1
  hi=hi0
  if len(classes)==1 and classes[0][0] is None:
   assert classes[0][1] is None
  else:
   t=lo
   for lo2,hi2,_ in sorted(classes,key=lambda z:Q(z[0])):
    assert lo2 is not None and hi2 is not None and Q(lo2)==t and t<Q(hi2)<=1
    t=Q(hi2)
   assert t==1
 assert hi==1
 # Every check recomputes exact upper/lower intervals; could use certificates
 # generated by another implementation. This version generates on the fly.
 payload=[[i,lo,hi,lo2,hi2,[str(Q(u,data["w_den"])) for u in w]] for i,lo,hi,lo2,hi2,w in data["classes"]]
 from concurrent.futures import ProcessPoolExecutor
 def check_record(arg,record):
  certs=record["proof"]
  assert certs[0][0]=="0" and Q(certs[-1][1])==1
  p=Q(0)
  w=list(map(Q,arg[5]));xs=[[Q(4,5),Q(arg[1]),Q(arg[2])]]
  if arg[3] is not None:xs.append([Q(11,20),Q(arg[3]),Q(arg[4])])
  for info in certs:
   a,b=Q(info[0]),Q(info[1]);assert a==p<b and not any(a<s<b for s in lev)
   if info[2]=="pointwise-.8":
    assert b<=Q(2,100) and min(lev)>b
    assert (FI(1-b)/(1-iv.log(FI(Q(4,5))))).a>FI(Q(4,5)).b
   else:
    assert check_entry(lev,w,xs,info)>=FI(target).b
   p=b
 if workers>1:
  with ProcessPoolExecutor(max_workers=workers) as exe:
   from itertools import repeat
   for ar,re in zip(payload,exe.map(optimize_one_cert,payload,repeat(target))):
    check_record(ar,re)
 else:
  for ar in payload:check_record(ar,optimize_one_cert(ar,target))
 print("FULL PROOF VERIFIED",target)
if __name__=="__main__":
 import json,sys
 replay(json.load(open(sys.argv[1])),workers=int(sys.argv[2]) if len(sys.argv)>2 else 1)
