// Theorem 53. Prove R < (68/25)*delta/K for either number of absent ranks.
// Reuses the first tests of single/active.cpp with a simpler estimate for low scores.
#include "interval.hpp"

struct Region { I A,u,R,M,p; };

struct Test {
 I h;  // lower bound on 1 / (maximum number of active ranks)
 double K;
 long nodes=0,leaves=0;
 int depth=0;

 I c0(double A)const{I x=h*A;
     return expI(I(A)*(1+x*(.5+x*(I(1)/3+x*(.25+x/5)))));}
 I base(double A,double R,double u)const{
  I L=logI(1+I(A)*(1-I(u))/(I(R)+u));
  I x=h*L;
  I t=1;
  for(int i=6;i>=2;--i)t=1+x*t/i;
  return L*t;
 }
 double score(double d,double m,double v)const{
  if(v<=d)return 0;
  return (K*sq(I(v)-d)/(4*(I(v)*d-(I(m)/4)*(I(v)-d)))).h;
 }
 bool check(Region reg){
  auto [A,u,R,M,p]=reg;
  h=I(p.l)/(1-I(p.l));
  K=((101+89*I(p.h))/25).h;
  I a=A*(1-u);
  double C=c0(A.l).l;
  if(((1+R+M)*C-a*(I(K)+1)).l>0)return true;
  double delta=((I(C)-1)*(1+I(R.l))-A.l+A.l*I(u.l)).l;
  if((I(delta)/K*68/25).l>R.h)return true;
  double d=((I(delta)+C*I(M.l))/K).l;
  need(d>0 && (I(d)-I(M.l)/4).l>0,"low denominator");
  if(d>=R.h)return true;
  double zmax=(I(A.h)*(1-I(u.h))/base(A.h,R.h,u.h)).h;
  if(d>=zmax)return true;
  double bmax=min(zmax,R.h);

  // U/A <= 1+gain-penalty.  Bdiv <= C/A.
  I J=sq(I(A.h))/4-I(R.l)*A.h*.5+sq(I(R.l))*.5*logI(1+I(A.h)/R.l);
  I gain=J/A.h;
  gain=(1-2*h)*pospart(gain-h*.1875*sq(pospart(I(A.l)-R.h))/I(A.h))/(1-h);
  I penalty=u.l*(I(R.l)+u.l*(1+I(A.h)))/(I(R.l)+A.h+u.l);
  double Bdiv=(A.h<.8?(c0(A.h)/A.h):I(2.71)).l;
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

  return false;
 }
 void visit(Region r,int dep){
  ++nodes;depth=max(depth,dep);
  if(check(r)){++leaves;return;}
  if(dep>=100||nodes>100000000){
   for(auto x:{r.A,r.u,r.R,r.M,r.p})x.print();
   puts("");fflush(stdout);fail("unresolved activation box");
  }
  I *a=&r.A;double v=a->wid();
  auto better=[&](I &x,double c){if(x.wid()*c>v){a=&x;v=x.wid()*c;}};
  better(r.u,2.);better(r.R,4.);better(r.M,2.);better(r.p,1.5);
  double m=a->mid(),h=a->h;
  need(a->l<m&&m<h,"activation split");
  a->h=m;visit(r,dep+1);
  *a=I(m,h);visit(r,dep+1);
 }
 void run(){
  I p(0,(I(1)/7).h);
  need(((101+89*p)/25).h<(I(91)/20).l,"cap");
  visit({I(.22,1),I(0,.52),I(.004,1.05),I(0,1.05),p},0);
  need(nodes+1==2*leaves,"activation cover");
  printf("PASS R < (68/25) delta/K nodes=%ld leaves=%ld depth=%d\n",nodes,leaves,depth);
 }
};
int main(){
 envcheck();
 Test t{};t.run();
}
