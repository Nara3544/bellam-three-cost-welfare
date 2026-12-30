#include "tune.hpp"
#include "filter.hpp"
using namespace cert;
struct Limits{
 I r{2,0},Q{2,0},A{2,0},D{2,0},a{2,0},B{2,0};
 void add(const Domain &d,I step,I b,I low){
   r=hull(r,d.r);Q=hull(Q,d.Q);A=hull(A,d.A);a=hull(a,step);B=hull(B,b);
   D=hull(D,low);
 }
 void print(int start,int end,long n){
    printf("m %d..%d nodes %ld r Q A a B d/k ",start,end,n);for(I y:{r,Q,A,a,B,D})show(y);puts("");fflush(stdout);
 }
};
int main(){
 int m0=7;
 for(int m=m0;m<=200;){
   int end=m<16?m:m<23?m+1:m<35?m+3:m<50?m+5:m<80?m+11:m<130?m+24:m<200?199:0;
   Fit<> w(m);w.solve(28);I K=precise_witness(w.r,w.a).h;
   std::vector<Box> todo={{{.01,.38},{.33,1.35}}};Limits z;
   long n=0;
   while(!todo.empty()){
      auto b=todo.back();todo.pop_back();auto [r,Q]=b;I A=Q-r;
      if(A.l>1||A.h<.25)continue;
      auto split=[&](){
         require(max(Q.width(),r.width())>2e-7,"region width");
         auto [x,y]=divide(b,2.);todo.push_back(x);todo.push_back(y);
      };
      ++n;
      if(A.l<.2||Q.width()>.018){split();continue;}
      Domain D(r,Q,K,end);
      if(!cap(D)||(D.d0-K*r).l>0)continue;
      I xx=Xmax(D);I low=(D.d0+D.C0*ea(end?coarseX(A,end):I(0)))/K;
      if(!(D.Q.subset({.40,.89})&&D.beta.l>=1.019&&D.J.l>=.97&&D.r.l>=.022&&xx.h<xdef(.36).l)){split();continue;}
      Metric met(D,.36);
      I u=-D.F;
      if(end)u-=.5*D.C0*D.H*sq(coarseX(A,end))+D.K*max(0.,met.lower)*power(A,3)/sq(I(end));
      u/=met.factor;
      if(u.h<0)continue;
      I bb=pos(u/D.lam(Q)),step=root(pos(bb));
      bb=I(0,min(bb.h,(2*xx).h));step.l=0;
      if(end){
         I s=imetric(D,r,Q,Q.width()>.003?8:24);
         if(s.l<=0){split();continue;}
         if((u*end-sq(s)).h<0)continue;
         require(sq(s).l>=u.h,"monotonicity");
         I step2=(s+root(pos((end-1)*(end*u-sq(s)))))/(end*root(D.lam(Q)));
         step.h=min(step.h,step2.h);
      }
      bool safe=r.subset({.04,.18})&&Q.h<.75&&A.h<=.64&&step.h<=.23&&low.l>.022&&bb.h*.5<r.l;
      if(!safe&&Q.width()>.0005){split();continue;}
      if(!safe){
          printf("limit m %d..%d ",m,end);for(I y:{r,Q,A,step,bb,low})show(y);puts("");fflush(stdout);return 1;
        }
      z.add(D,step,bb,low);
   }
   z.print(m,end,n);
   if(!end)break;m=end+1;
 }
}
