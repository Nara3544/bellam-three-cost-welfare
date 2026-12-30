// Elementary tests needed for the maximal-profit prefix.
#include "arithmetic.hpp"
using namespace cert;
namespace {
const I cap=I(91)/20;
struct Top {
   struct Point{I B,r;};
   static bool pass(Point z){
      auto [B,r]=z;
      I C=(1+r)*B;
      I Z(max((C/(1+cap)).l,((B-1)+r*(B-1-cap)).l),logi(B).h);
      if(Z.empty())return true;
      I h=1+Z/(1+r);
      double lo=max(1.,h.l);
      for(int i=0;i<12;i++){
        if(B.h<(2+r*lo).l)return true;
        I y=C*lo/(cap+lo);
        if(y.l>1)return true;
        I g=1+logi(1+Z/(1+r-I(y.l,1)));
        lo=max(lo,g.l);
      }
      return false;
   }
   long nodes=0;int deep=0;
   bool split(Point z,int depth=0){
      ++nodes;deep=max(deep,depth);
      if(pass(z))return true;
      if(depth>=60){
        show(z.B);show(z.r);puts("");return false;
      }
      auto l=z,r=z;
      if(z.B.width()>=2*z.r.width())l.B.h=r.B.l=z.B.mid();
      else l.r.h=r.r.l=z.r.mid();
      return split(l,depth+1)&&split(r,depth+1);
   }
};
struct Slope {
   struct Point{I B,t,u;};
   static bool pass(Point p){
      auto [B,t,u]=p;
      if((t+u).l>1||(B*t).l>=1)return true;
      // C=exp(B(1-t))/(1-Bt)-1. The positive coefficients of C
      // increase with t. Take the series through degree eight.
      I e=0,c=1;
      I prev=1;
      for(int j=1;j<=8;j++){
         prev=prev*(1-I(t.l))/j;
         c=c*t.l+prev;
         if(j>=2)e+=power(I(B.l),j-2)*c;
      }
      I C=I(B.l)+sq(I(B.l))*e;
      if(C.l>=cap.h)return true;
      I R=e.l/(cap-C.l);
      I h=expi(-B*pos(1-t-u));
      I general=.5*B*(inv(R)+B)*(.25/h+B*t);
      if(general.h<1)return true;
      I v=B*R+u+t*h;
      if(v.l<=0)return false;
      I bound=.5*(1-sq(t))*t*sq(B)*(1+B*R)*(inv(sq(v))+u/(R*v));
      return bound.h<1;
   }
   long nodes=0;int deep=0;
   bool split(Point p,int depth=0){
      ++nodes;deep=max(deep,depth);
      if(pass(p))return true;
      if(depth>=60){
        show(p.B);show(p.t);show(p.u);puts("");return false;
      }
      auto a=p,b=p;
      if(p.B.width()>=max(p.t.width(),p.u.width()))a.B.h=b.B.l=p.B.mid();
      else if(p.t.width()>=p.u.width())a.t.h=b.t.l=p.t.mid();
      else a.u.h=b.u.l=p.u.mid();
      return split(a,depth+1)&&split(b,depth+1);
   }
};
}
int main(){
  Top t;
  require(t.split({{2,5.56},{.006,4}}),"low moment");
  printf("PASS top contact moment, nodes=%ld depth=%d\n",t.nodes,t.deep);
  Slope s;
  require(s.split({{0,1.8},{0,1},{0,1}}),"prefix slope");
  printf("PASS increasing raw prefix, nodes=%ld depth=%d\n",s.nodes,s.deep);
}
