#include "scalars.hpp"
using namespace cert;
int main(){
 for(int m:{7,8,9}){
   I K=witness(m).h; require(K.h<(I(91)/20).l,"witness exceeds activation cap");
   std::vector<Box> todo={{{.003,4.},{.2,1.8}}};
   long t=0;
   I rr(2,0),aa(2,0),qq(2,0);
   while(todo.size()){
     Box b=todo.back();todo.pop_back();t++;
     auto [r,A]=b;
     I Q=r+A,u=logi(1+A/r);
     I C=(1+r)*expi(A);
     if(m<9)C*=1+.5*sq(A)/m;
     I d=C-1-Q;
     I G=A+.5*(.5*sq(A)-r*A+sq(r)*u);
     I h=1+u;
     if(m<9)h+=.5*sq(u)/m;
     if((d-K*r).l>0||(1+Q+d*h-K*G).l>0)continue;
     if(r.width()>.002||A.width()>.002){
       auto [x,y]=divide(b);todo.push_back(x);todo.push_back(y);continue;
     }
     rr=hull(rr,r);aa=hull(aa,A);qq=hull(qq,Q);
   }
   printf("m=%d%s n=%ld r A Q ",m,m==9?"+":"",t);show(rr);show(aa);show(qq);puts("");
   require(rr.subset({.01,.38})&&aa.subset({.25,1.})&&qq.subset({.33,1.35}),"first cut");
 }
}
