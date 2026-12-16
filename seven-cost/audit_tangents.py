"""Seven costs: nonexhaustive arithmetic audit for two different tangent checkers.
Run in same directory as sources, with Python 3.10+ and g++ C++20. The small
switch slab 13 is replayed exactly. No full hazard or large slab replay here.
"""
from fractions import Fraction as F
import hashlib, random, subprocess, tempfile
from math import prod
from pathlib import Path

B=1<<40
K=F(462573,100000)
names=['six_bregman_affine_candidate.cpp','verify_outer_affine_switch.cpp']
assertions=0
def evaluate(a,s):
    # Forward value/gradient of the log-lemma's normalized deficit using
    # original independent z. No optimized closed expressions used by C++.
    class J:
        def __init__(self,v,d=(0,)*6):
            self.v,self.d=F(v),tuple(d)
        def __add__(self,g):
            if not isinstance(g,J):g=J(g)
            return J(self.v+g.v,[x+y for x,y in zip(self.d,g.d)])
        __radd__=__add__
        def __neg__(self):return J(-self.v,[-x for x in self.d])
        def __sub__(self,g):return self+(-g)
        def __rsub__(self,g):return (-self)+g
        def __mul__(self,g):
            if not isinstance(g,J):g=J(g)
            return J(self.v*g.v,[x*g.v+y*self.v for x,y in zip(self.d,g.d)])
        __rmul__=__mul__
        def inv(self):
            return J(1/self.v,[-x/(self.v*self.v) for x in self.d])
        def __truediv__(self,g):
            if not isinstance(g,J):g=J(g)
            return self*g.inv()
        def __rtruediv__(self,g):return self.inv()*g
    V=1+sum(a)*(1-s)
    z=[J((s+sum(a[:i+1])*(1-s))/V,[int(i==j) for j in range(6)]) for i in range(6)]
    q=prod(1-v for v in a)
    r=[None]*6+[J(1)]
    for i in reversed(range(6)):r[i]=(1-a[i])*r[i+1]+a[i]*z[i]
    ell=(r[0]/q-1)/K
    R=1/K-sum(a)
    for i in range(6):
        x=a[i]*(r[i+1]/z[i]-1)
        R=R+ell*(a[i]/z[i]+x*x/(1-x))
        ell=(1-a[i])*ell+a[i]*z[i]
    R=R+ell
    b=[1+sum(a[i+1:]) for i in range(6)]
    def cone(g):
        G=[g[i]+a[i]*sum(g[:i]) for i in range(6)]
        H=sum(G)
        return H,[sum(G[i:])-H*sum(a[i:])/b[0] for i in range(1,6)]
    H,mu=cone(R.d)
    beta=[a[i]*((13*prod(1-x for x in a[i+1:])-1)*F(1,12)+(13*q-1)*prod(1-x for x in a[:i])/(12*K*q)) for i in range(6)]
    Q=sum(beta[i]*b[i]*b[i]/z[i].v for i in range(6))
    k=[H*beta[i]*b[i]/(z[i].v*Q) for i in range(6)]
    h2,mu2=cone([R.d[i]-k[i] for i in range(6)])
    assert h2==0
    return [R.v,H,*R.d,*mu,*[e.v for e in z],Q,*beta,*mu2]
def driver(six):
    start=Path(names[not six]).read_text().split('\nint main(')[0]+'\n'
    source=r"""
void emit(const T& x){auto r=x.value();printf(" %lld %lld",(long long)r.l,(long long)r.h);}
int main(){
 for(;;){
  Box x;
  for(int i=0;i<7;i++){
   long long l,h;
   if(scanf("%lld%lld",&l,&h)!=2)return 0;
   x[i]=A(l,h);
  }
  Eval e(x);
  emit(e.R);emit(e.H);
  for(int i=0;i<6;i++)emit(e.g[i]);
  for(int i=1;i<6;i++)emit(e.mu[i]);
  for(int i=0;i<6;i++)emit(e.z[i]);
"""
    if six:source+=r"""
  T beta[6],Q=0;weights(x,e,beta,Q);
  emit(Q);
  for(int i=0;i<6;i++)emit(beta[i]);
  const T c=e.H/Q;
  for(int j=1;j<6;j++){
   T late=0,early=0;
   for(int i=1;i<j;i++)early=early+(e.part[i+1]-T(x[0],0))*beta[i]*e.b[i]/e.z[i];
   for(int i=j;i<6;i++)late=late+e.b[i]*beta[i]*e.b[i]/e.z[i];
   const T mu1=(late*(1+e.part[j]-T(x[0],0))+early*e.ta[j])/e.b[0];
   emit(e.mu[j]-c*mu1);
  }
  try{(void)gate(x,e);}catch(const Error&){}
"""
    else:source+=r"""
  try{(void)prize(x,e,true);}catch(const Error&){}
"""
    return start+source+'  puts("");\n }\n}\n'
def tests(six):
    rand=random.Random(717161)
    boxes=[]
    coords=[]
    for i in range(36):
        while True:
            a=[rand.randint(B//125+1,B//4) for _ in range(6)]
            if 3*B//8<sum(a)<3*B//4:break
        s=rand.randint(B//37+1,3*B//8)
        mid=a+[s]
        for trial in range(3):
            radii=[0]*7 if not trial else [rand.randint(1,B//1024) for _ in range(7)]
            if six:radii[-1]=0
            box=[(c-r,c+r) for c,r in zip(mid,radii)]
            data=[F(rand.choice(pair) if trial==1 else rand.randint(*pair),B) for pair in box]
            coords.append(data)
            boxes.append(' '.join(str(k) for pair in box for k in pair))
    return '\n'.join(boxes)+'\n',coords
flags=['g++','-std=c++20','-O2','-fsanitize=undefined','-fno-sanitize-recover=all','-I.']
with tempfile.TemporaryDirectory() as directory:
    out=str(Path(directory)/'test')
    for source in names:
        payload=Path(source).read_bytes()
        print(source,hashlib.sha256(payload).hexdigest(),flush=True)
        print('normalized terminal LF',hashlib.sha256(payload.rstrip(b'\n')+b'\n').hexdigest(),flush=True)
    for six in [True,False]:
        prog=driver(six)
        subprocess.run(flags+['-x','c++','-','-o',out],input=prog,text=True,check=True)
        text,coords=tests(six)
        data=subprocess.run([out],input=text,capture_output=True,text=True,check=True).stdout.splitlines()
        assert len(data)==len(coords)
        for row,xyz in zip(data,coords):
            actual=evaluate(xyz[:6],xyz[6])[:31 if six else 19]
            vals=list(map(int,row.split()))
            assert len(vals)==2*len(actual)
            for i,v in enumerate(actual):
                assert vals[2*i]<=B*v<=vals[2*i+1],(xyz,i,v,vals[2*i:2*i+2])
                assertions+=1
        print('PASS',names[not six],len(data),'exact rational probes',flush=True)
    print('enclosures',assertions,flush=True)
    subprocess.run(flags+[names[1],'-o',out],check=True)
    subprocess.run([out,'13'],check=True)
