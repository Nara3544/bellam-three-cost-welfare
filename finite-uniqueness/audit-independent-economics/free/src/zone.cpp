#include "collective.hpp"
#include <chrono>
using namespace cert;
struct Grid {
 I r,Q;int depth;
};
int main(int argc,char **argv){
 constexpr int m=200;
 int start=argc>1?std::atoi(argv[1]):0;
 int num=argc>2?std::atoi(argv[2]):1;
 require(0<=start&&start<num&&num<=128,"parts");
 I R{.0605,.0777},Q{.6122,.6618},K{4.0378,4.05576};
 double B=.00256,cap=.01124;
 std::vector<Grid> v;
 I r0=R.l+I(start)*(I(R.h)-R.l)/num,r1=R.l+I(start+1)*(I(R.h)-R.l)/num;
 v.push_back({I(start?r0.l:R.l,start+1<num?r1.h:R.h),Q,0});
 long t=0,n=0,errors=0;
 double worst=0,wloss=0,minmargin=1.;
 auto st=std::chrono::steady_clock::now();
 while(!v.empty()){
   auto [r,q,d]=v.back();v.pop_back();
   if(cut(r-.25*(q-.64),I(.06714,.07252)).empty())continue;
   t++;if(t%100==0){printf("node %ld accepted %ld failures %ld, current r %.6f Q %.6f\n",t,n,errors,r.l,q.l);fflush(stdout);}
   auto split=[&](){
     auto [x,y]=divide({r,q},1.6);
     v.push_back({x.r,x.Q,d+1});v.push_back({y.r,y.Q,d+1});
   };
   if(q.width()>.002||r.width()>.0015){split();continue;}
   Checker c;c.e.init(r,q,K,I(0,B),cap);
   c.pot.r=r.l;
   c.step=.004;c.nb=3;c.cutoff=.09;
   if(d>=13){c.step=.003;c.nb=4;}
   if(d>=15){c.step=.002;c.nb=5;c.cutoff=.07;}
   bool ok=c.check()&&c.ratio<.96;
   if(!ok) {
     if(q.width()>.00025||r.width()>.00021){split();continue;}
     c.step=.0016;c.nb=6;c.cutoff=.08;c.minmargin=1;
     if(!c.check()||c.ratio>=.96){
       if(++errors<12){printf("failed r=%.6f:%.6f Q=%.6f:%.6f at q=%.7g ratio %.4f loss %.4f\n",r.l,r.h,q.l,q.h,c.failureQ,c.ratio,c.loss);fflush(stdout);}
       if(errors>=12)break;
       continue;
     }
   }
   n++;worst=max(worst,c.ratio);wloss=max(wloss,c.loss);minmargin=min(minmargin,c.minmargin);
 }
 printf("%s count=%d subrange=%d/%d nodes=%ld accepted=%ld errors=%ld max ratio=%.8g max loss=%.8g min margin=%.8g margin=%a time=%.2fs\n",errors?"FAIL":"PASS",m,start,num,t,n,errors,worst,wloss,minmargin,convexity,std::chrono::duration<double>(std::chrono::steady_clock::now()-st).count());
 return errors?1:0;
}
