// See ACTIVATION.md and COLLAPSE.md. Every exclusion uses outward closed intervals.
#include "caps.hpp"
#include "global/direct.hpp"

struct Region { I A,u,R,M; };

struct Test {
 int N;                 // bound on live ranks, 0 means no bound
 double K;              // an upper bound on odds, itself a fixed binary number
 bool one;              // the inactive positive ranks consist of just one cost
 long nodes=0,partial=0,leaves=0,tails=0;
 int depth=0;

 I c0(double A)const{return N?inv(powi(1-I(A)/N,N)):expPoint(A);}
 I base(double A,double R,double u)const{
  I L=logI(1+I(A)*(1-I(u))/(I(R)+u));
  return N?N*(expI(L/N)-1):L;
 }
 double score(double d,double m,double v)const{
  if(v<=d)return 0;
  return (K*sq(I(v)-d)/(4*(I(v)*d-(4*I(m)/27)*(I(v)-d)))).h;
 }
 bool check(Region reg){
  auto [A,u,R,M]=reg;
  I a=A*(1-u);
  double C=c0(A.l).l;
  if(((1+R+M)*C-a*(I(K)+1)).l>0)return true;
  double delta=((I(C)-1)*(1+I(R.l))-A.l+A.l*I(u.l)).l;
  double d=((I(delta)+C*I(M.l))/K).l;
  need(d>0 && (I(d)-4*I(M.l)/27).l>0,"low denominator");
  if(d>=R.h)return true;
  double zmax=(I(A.h)*(1-I(u.h))/base(A.h,R.h,u.h)).h;
  if(d>=zmax)return true;
  double bmax=min(zmax,R.h);

  // U/A <= 1+gain-penalty.  Bdiv <= C/A.
  I J=sq(I(A.h))/4-I(R.l)*A.h*.5+sq(I(R.l))*.5*logI(1+I(A.h)/R.l);
  I gain=J/A.h;
  if(N==1)gain=0;
  else gain=(N-2)*(gain-.375*sq(pospart(I(A.l)-R.h))/(2*N*I(A.h)))/(N-1);
  I penalty=u.l*(I(R.l)+u.l*(1+I(A.h)))/(I(R.l)+A.h+u.l);
  double Bdiv=((A.h<(I(N)/(1+N)).l)?c0(A.h)/A.h:powi(1+I(1)/N,N+1)).l;
  double slope=((K*(1+gain-penalty)-I(Bdiv)*(1+I(R.l)))/(1-u)).h;
  double Bovera=(I(Bdiv)*(1+I(R.l))/(1-I(u.l))).l;
  auto L=[&](double v){return score(d,M.l,v);};
  auto val=[&](double b,double z){return (I(b)*(I(M.l)+z)/(I(M.l)+b)).h;};
  auto excessLow=[&](double z){
   return (I(L(val(bmax,z)))-I(C)*(1+I(z)/a.h)).h;
  };

  // Two convex upper bounds. On each pass keep the part where the chord is >= 0.
  double Dmax=(I(R.h)+u.h+A.h*(1-I(u.h))).h;
  double cp=(I(K)*Dmax).h;
  double m1=(I(Bovera)+K*(I(Dmax)/zmax-1)).l;
  double zl=d,zh=zmax;
  for(int step=0;step<4;++step){
   auto test=[&](double z){
    I raw=step%2?I(cp)-I(m1)*z:I(slope)*z;
    return (raw-delta+I(M.h)*max(0.,excessLow(z))).h;
   };
   double fl=test(zl),fh=test(zh);
   if(fl<0&&fh<0)return true;
   if(fl<0)zl=max(zl,(I(zl)+(I(zh)-zl)*(-fl)/(I(fh)-fl)).l);
   if(fh<0)zh=min(zh,(I(zh)-(I(zh)-zl)*(-fh)/(I(fl)-fh)).h);
   if(zl>zh)return true;
  }
  bmax=min(zh,bmax);
  if(d>=bmax)return true;

  ++partial;
  // Partial collapse.  c = 1 - n*min(1,(1+R-b)w/(1+R-z)).
  auto tail=[&](double b0,double b1,double z0,double z1){
   ++tails;
   if(b0>z1||b1<=d)return true;
   z0=max(z0,b0);
   b1=min(b1,z1);
   double hi=val(b1,z1);
   I w=I(z0)/a.h;
   double p=(1+w).l;
   if(!one&&L(b1)>C)return false;
   I den=1+I(R.h)-z0;
   if(den.h<=0)return true;
   double i=max(w.l,(w*(1+I(R.h)-b1)/den.h).l);
   double ch=(1-I(b0)/(I(M.h)+b0)*min(1.,i)).h;
   double y=(I(ch)/p).h;
   if(one){
    double single=(K*(I(z1)-b0)/(I(M.l)+b0)*(1-I(d)/b1)).h;
    return (I(y)*min(L(hi),single)).h<C;
   }
   double n=(I(b1)/(I(M.l)+b1)).h;
   double bavg=((y*I(hi)+n*I(b1))/(I(y)+n)).h;
   return ((I(n)+y)*L(bavg)).h<C;
  };
  if(tail(d,bmax,zl,zh))return true;
  int k=reg.A.wid()>.04?1:reg.A.wid()>.015?2:4;
  if(k==1)return false;
  auto cuts=[&](double lo,double hi){
   std::array<double,5> v{};
   v[0]=lo;
   for(int i=1;i<k;++i)v[i]=std::clamp(lo+(hi-lo)*i/k,v[i-1],hi);
   v[k]=hi;
   return v;
  };
  auto x=cuts(zl,zh),b=cuts(d,bmax);
  for(int i=k;i>0;--i){
   if(tail(d,bmax,x[i-1],x[i]))continue;
   for(int j=k;j>0;--j)if(!tail(b[j-1],b[j],x[i-1],x[i]))return false;
  }
  return true;
 }
 void visit(Region r,int dep){
  ++nodes;depth=max(depth,dep);
  if(check(r)){++leaves;return;}
  if(dep>=80||nodes>5000000){
   for(auto x:{r.A,r.u,r.R,r.M})x.print();
   puts("");fflush(stdout);fail("unresolved activation box");
  }
  I *a=&r.A;double v=a->wid();
  auto better=[&](I &x,double c){if(x.wid()*c>v){a=&x;v=x.wid()*c;}};
  better(r.u,2.);better(r.R,4.);better(r.M,2.);
  double m=a->mid(),h=a->h;
  need(a->l<m&&m<h,"activation split");
  a->h=m;visit(r,dep+1);
  *a=I(m,h);visit(r,dep+1);
 }
 void run(){
  need(N>=1&&K<5.652,"activation parameters");
  visit({I(.17,1),I(0,N==1?0.:.60),I(.0024,1.45),I(0,1.45)},0);
  need(nodes+1==2*leaves,"activation cover");
  printf("PASS N=%d K=%.7f one=%d nodes=%ld leaves=%ld depth=%d partial=%ld tails=%ld\n",
         N,K,int(one),nodes,leaves,depth,partial,tails);fflush(stdout);
 }
};

int main(){
 envcheck();
 // The first entry is r, followed by hazards. All have denominator 10,000.
 const int points[][7]={
  {1440,1769,2261},
  {1216,1183,1521,1747},
  {1087,873,1127,1291,1418},
  {1005,686,881,1014,1109,1190},
  {949,563,716,827,906,969,1024}
 };
 for(int m=2;m<=6;m++){
  direct::V z{};
  I cap=shortCap(m);
  for(int i=0;i<=m;i++)z[i]=I(points[m-2][i])/10000;
  z[m+1]=cap;
  I T=direct::Tree(m,z).total().f;
  need(T.h<0,"small trial");
  printf("PASS trial m=%d ",m);T.print("T=");puts("");
  for(bool one:{false,true}){
   int count=m-1-int(!one);
   if(count==0)continue;
   Test a{count,cap.h,one};
   a.run();
  }
 }
}
