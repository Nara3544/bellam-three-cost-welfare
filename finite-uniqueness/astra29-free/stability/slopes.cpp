// Explicit lower bound on the first variation of the true high-price tree
// when we lower all normalized profits after any fixed cut by the same amount.
#include "local.hpp"
using namespace cert;
constexpr double wanted=.25;
long leaves=0,front_count=0,tail_count=0;
double margin=1000;
void accept(double x,double y){
  require(max(x,y)>wanted,"insufficient margin");
  margin=min(margin,max(x,y));
  ++leaves;
  if(x>y)++front_count;else ++tail_count;
}
void stats(){
  printf("leaves=%ld prefix=%ld suffix=%ld min=%.11g\n",leaves,front_count,tail_count,margin);
  leaves=front_count=tail_count=0; margin=1000;
}
std::pair<double,double> lower(I r,I Q,I k,I C,I d,I H,I x,I p,I WoverL){
  I N=k-d/x,den=1-sq(p)/(2*x);
  require(den.l>0 && (2*r+p).l>0,"prefix denominator");
  double upper=min((1+k).h,(N/den).h);
  I pre=d/(r*x)-upper-(1+k)*H+k*p/(2*r+p);
  double ratio=min(inv(x).h,WoverL.h);
  if(N.l>=1)ratio=min(ratio,((1+x)*ratio-1).h);
  I rhs=pos(k-(1-p)*N);
  I tail=I(max(N.l,(C/(Q-r)).l))+H-rhs*I(max(0.,ratio));
  return {pre.l,tail.l};
}
void finite_cuts(){
 for(int m=7;m<200;m++){
    const auto t=m<12?Target(m,.001,.0035,.023,.006):Target(m,.0005,.002,.03,.01);
    auto box=t.tube();
    I p=0;
    for(int i=0;i<m-1;i++){
       const auto& s=box.t[i];
       p+=s.a;
       I wl=inv(s.z);
       if((box.Q-s.z).l>0)wl=s.H/(box.Q-s.z);
       auto [u,v]=lower(box.r,box.Q,box.k,box.C,box.d,box.h-1,s.z,p,wl);
       if(max(u,v)<=wanted)printf("failed m=%d, j=%d, %.9g %.9g\n",m,i+1,u,v);
       accept(u,v);
    }
 }
 printf("PASS m=7..199 ");stats();
}
struct CutBox {I r,Q,t;int depth;};
void infinite_cuts(){
 std::vector<CutBox> todo={{{.0605,.0777},{.6122,.6618},{0,1},0}};
 long tested=0,pruned=0;
 I k(4.0378,4.05576),B(0,.00256),last(.01124);
 while(!todo.empty()){
   auto b=todo.back();todo.pop_back();++tested;
   auto [r,Q,t,depth]=b;
   if(cut(r-.25*(Q-.64),{.06714,.07252}).empty()){++pruned;continue;}
   I A=Q-r,p=t*A,L=(1-t)*A,x=r+p;
   x=cut(x,Q-L);
   I X=B*(.5+last/(3*(1-last)));
   I d0((expi(I(Q.l)-r.h)*(1+I(r.h))-1-Q.l).l,
         (expi(I(Q.h)-r.l)*(1+I(r.l))-1-Q.h).h);
   I d=d0+(1+Q+d0)*(expi(pos(X))-1),C=1+Q+d;
   I hc=tab.hc(r,Q),em=1+A*(Q-r*hc);
   I H=hc-1+I(0,(em*B/(r*Q)).h);
   I wl=inv(x);
   if(L.l>0)wl=(tab.hc(x,Q)-1)/L+em*last/(x*Q);
   // p^2/x <= p since r>0. Split before a wide interval ratio can hide it.
   if((1-sq(p)/(2*x)).l>0){
      auto [u,v]=lower(r,Q,k,C,d,H,x,p,wl);
      if(max(u,v)>wanted){accept(u,v);continue;}
      if(depth>=42){
        printf("r %.10g Q %.10g t %.10g x %.10g C %.10g H %.10g u %.10g v %.10g\n",r.mid(),Q.mid(),t.mid(),x.mid(),C.mid(),H.mid(),u,v);
        require(false,"long margin");
      }
   }
   ++b.depth;CutBox c=b;
   require(b.depth<45,"split depth");
   if(r.width()*8>max(2*Q.width(),t.width()))b.r.h=c.r.l=r.mid();
   else if(2*Q.width()>t.width())b.Q.h=c.Q.l=Q.mid();
   else b.t.h=c.t.l=t.mid();
   todo.push_back(b);todo.push_back(c);
 }
 printf("PASS m>=200 tested=%ld exterior=%ld ",tested,pruned);stats();
}
int main(){
 setbuf(stdout,nullptr);
 finite_cuts();
 infinite_cuts();
}
