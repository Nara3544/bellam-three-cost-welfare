#include "filter.hpp"
using namespace cert;
// m=0 proves the continuous lower bound. m=200 covers m>=200 by zero-padding.
int main(){
 for(int m:{0,200}){
   I K=m==0?I(up(4.0378)):I(witness(m).h);
   int end=0;
   std::vector<Box> todo={{{.01,.38},{.33,1.35}}};
   I rr(2,0),qq(2,0),bb(2,0),jj(3,0),xx(1,0);
   long t=0;
   while(todo.size()){
     Box b=todo.back();todo.pop_back();t++;
     auto [r,Q]=b;I A=Q-r;
     if(A.l>1||A.h<.25)continue;
     auto split=[&](){auto [x,y]=divide(b,2);todo.push_back(x);todo.push_back(y);};
     if(A.l<.2||Q.width()>.016){split();continue;}
     Domain D(r,Q,K,end);
     if(!cap(D))continue;
     if(m==0){
       require(Q.width()>1e-8,"continuous lower");split();continue;
     }
     if((D.d0-K*r).l>0)continue;
     I x=Xmax(D);
     if(Q.width()>.0011){split();continue;}
     rr=hull(rr,r);qq=hull(qq,Q);bb=hull(bb,D.beta);jj=hull(jj,D.J);xx=hull(xx,x);
   }
   if(m==0){
     printf("PASS continuous lower > %.17g, boxes=%ld\n",K.l,t);
   }else{
     require(!rr.empty()&&rr.subset({.0497,.0961})&&qq.subset({.576,.7106}),"large domain");
     require(bb.l>=1.049&&jj.l>=1.53&&xx.h<=.00167&&K.h<=4.05576,"large constants");
     printf("PASS m>=200, boxes=%ld, r Q beta J X ",t);
     for(I y:{rr,qq,bb,jj,xx})show(y);
     puts("");
   }
 }
}
