// Testing only. Emit exact binary endpoints so that independent rational code can read them.
#include "finite.hpp"
double read_real(){
 double x;need(scanf("%lf",&x)==1&&std::isfinite(x),"test input");return x;
}
void emit(I v){need(std::isfinite(v.l)&&std::isfinite(v.h)&&v.l<=v.h,"test output");printf(" %a %a",v.l,v.h);}
void endrow(){puts("");}
void arithmetic(){
 I a=read_real(),b=read_real(),x=read_real(),s=read_real(),y=read_real(),z=read_real();
 for(I v:{a+b,a-b,a*b,a/b,sq(a),cube(b),root(b),expI(x),logI(b),excess(s),eis(y)})emit(v);
 auto c=coeff(s,z);
 for(I v:{c.omega,c.w0,c.w1})emit(v);
 endrow();
}
template<class T,class F>
void put_jet(const Jet<T>&j,F f){
 for(auto c:{j.f,j.dt,j.dtt,j.da,j.dq})emit(f(c));
}
void fields(){
 I q=read_real(),a=read_real(),K=read_real(),U=read_real(),d0=read_real(),d1=read_real(),d2=read_real(),t=read_real();
 I f(0,1);
 Model m{q,a,K,U,d0+f*(d1+d2*f),d1+2*f*d2,2*d2};
 auto z=iu(m,I(0)),ju=iu(m,t);
 auto vals=egh(m,t,ju,z);
 put_jet(ju.I0,[](I x){return x;});put_jet(ju.U0,[](I x){return x;});
 for(auto v:{vals.e,vals.g,vals.h})emit(v);
 Poly::tr=I(0,t.h);
 Poly pt(0,1,0,0);
 auto pj=iu(m,pt);auto pe=egh(m,pt,pj,z);
 Poly::tr=t;
 put_jet(pj.I0,[](Poly x){return x.eval();});put_jet(pj.U0,[](Poly x){return x.eval();});
 for(auto v:{pe.e,pe.g,pe.h})emit(v.eval());
 endrow();
}
void staircase(){
 int n=int(read_real());need(2<=n&&n<=9,"sample dimension");
 I r=read_real(),K=read_real(),A=0,P=1,x=0;
 Vec a(n);
 for(int i=0;i<n;i++){a[i]=read_real();A=A+a[i];P=P*(1-a[i]);x=x+excess(a[i]);}
 I C=(1+r)/P,Q=r+A,d=C-1-Q;
 Chamber c{};
 c.r=r;c.A=A;c.Q=Q;c.h=I(1,80);c.K=K;c.C=C;c.d=d;c.x=x;c.u=a[0];c.v=a[n-1];c.bet=c.u/c.r;
 need((d-K*r).h<=0,"activation in sample");
 Mesh g(c,n);
 need(g.init(),"sample init");g.a=a;
 for(int i=0;i<n;i++){
  g.q[i+1]=g.q[i]+a[i];g.p[i+1]=g.p[i]+a[i];
  if(i+1<n)need(g.b[i].cut(inv(a[i])-inv(a[i+1])),"nondecreasing widths");
 }
 for(int j=0;j<2;j++)need(g.tighten()&&g.shape(),"sample chart");
 need(g.suffix()&&g.prefix(),"sample recursion");
 for(int i=0;i<=n;i++){
  for(I x:{g.q[i],g.p[i],g.y[i],g.P[i],g.H[i],g.E[i],g.M2[i],g.M3[i],g.R[i],g.avgD[i],g.D[i],g.Db[i]})emit(x);
  if(i<n){emit(g.a[i]);emit(g.X[i]);}
  if(i+1<n){emit(g.b[i]);emit(g.c[i]);}
  endrow();
 }
 for(int i=0;i<n-1;i++){
  Pair pa{g.q[i],g.q[i+1],a[i],a[i+1],g.R[i],g.D[i],K,C*g.z.h,g.H[i+2],g.E[i+2],g.M2[i+2]};
  I tau(0,max(0.,(1-P/g.P[i+2]).h));
  I bb(0,10000),cc(0,1),cp(0,1);
  bool ok=pa.moment(bb,cc,tau),good=project_pair(pa,cp,g.M3[i+2],tau,inv(g.X[i]),inv(g.X[i+1]));
  for(I x:{I(ok),cc,I(good),cp})emit(x);
  endrow();
 }
 Driver h(g,12,0);
 need(h.g.setup(r,A,K)&&h.build(),"sample Hessian");
 for(int i=0;i<=n;i++){
  for(int j=0;j<=i;j++){
   int x=i==0?0:i+1,y=j==0?0:j+1;
   emit(h.m[x][y]+h.m[1][y]+h.m[x][1]+h.m[1][1]);
  }
  endrow();
 }
 // Narrow data for the three endpoint identities, including H_c and discretization errors.
 endbox::Point pt{r,A,K,c.u,c.v,x,g.Ecorr[0],g.Gcorr,0,-g.corrL[n-1],g.root2,g.root3};
 for(auto e:endbox::residual(pt))emit(e);
 endrow();
}
int main(){
 envcheck();
 int cmd;
 while(scanf("%d",&cmd)==1){
  if(cmd==1)arithmetic();
  else if(cmd==2)fields();
  else if(cmd==3)staircase();
  else fail("unknown test");
 }
 return 0;
}
