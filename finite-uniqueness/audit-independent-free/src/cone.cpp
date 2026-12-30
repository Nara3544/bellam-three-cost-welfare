#include "arithmetic.hpp"
using namespace cert;
namespace {
constexpr int N=640;
struct Band {
 double lo,hi;
 void run(){
   // R, P and U are normalized here by d.  The load is K/d = 1/D.
   I r(lo,hi),amax=.23,Amax=.64,Dlo=.022,lambda=1.15;
   require((I(N)/1000).h>=Amax.h&&amax.h<(I(231)/1000).l,"bin coverage");
   require((lambda*amax+logi(1-amax)).l>0,"survival");
   std::array<double,N> f{},g{},pr{};
   double mp=0,mg=0,mr=1,mv=0;
   for(int j=0;j<N;j++){
      I t=I(j,j+1)/1000;
      I x=r+t;
      I T=I(0,(1-expi(-lambda*pos(Amax-t))).h);

      // Upper on R_j(0) from adding the source terms and dropping survival.
      pr[j]=(1+.5*(sq(t)+2*r*t+I(0,min(sq(t).h,(amax*t).h)))/Dlo).h;
      // Work with estimates in each bin, including any number of steps whose two endpoints lie there.
      // Same bin first, then earlier bins.
      for(int i=j;i>=max(0,j-231);--i){
         I y=I(i,i+1)/1000,q=r+y,a=cut(t-y,I(0,amax.h));
         if(a.empty())continue;
         I u=q+a*(1-T);
         I c=2-a-sq(a)*T/u;
         I b=3-3*a-power(a,3)*T/u;
         require(c.l>0&&b.l>0&&(1-a*c).l>=0&&(1-a*b).l>=0,"decay");
         I L=2*a*x*pr[i]/power(u,3);
         if(i==j)f[j]=(L/c).h;
         else f[j]=max(f[j],(I(f[i])+a*pos(L-c*f[i])).h);
      }
      for(int i=j;i>=max(0,j-231);--i){
         I y=I(i,i+1)/1000,q=r+y,a=cut(t-y,I(0,amax.h));if(a.empty())continue;
         I u=q+a*(1-T);
         I b=3-3*a-power(a,3)*T/u;
         I L=6*sq(a)*x*pr[i]/power(u,4)+3*sq(a)*x*f[i]/sq(u);
         if(i==j)g[j]=(L/b).h;
         else g[j]=max(g[j],(I(g[i])+a*pos(L-b*g[i])).h);
      }
      mp=max(mp,f[j]);mg=max(mg,g[j]);
      I z=t.l;
      I R=expi(-t)+(z+(1-I(lo))*(expi(-z)-1))/hi-.5*(sq(t)+2*r*t)*mp;
      I rv=R-.5*T*(2*x+T)*f[j];
      I v=power(x+T,3)*g[j]/(6*R);
      if(!(rv.l>0&&R.l>0&&v.h<1)){
         printf("failure j=%d lo=%.3g ",j,lo);for(I w:{I(f[j]),I(g[j]),R,rv,v})show(w);puts("");throw std::runtime_error("cone");
      }
      mr=min(mr,rv.l);mv=max(mv,v.h);

   }
   printf("PASS r %.5f..%.5f P<=%.8g |P'|<=%.8g R>=%.8g ratio<=%.8g\n",lo,hi,mp,mg,mr,mv);
 }
};
}
int main(){
 for(auto s:{Band{.04,.05},Band{.05,.06},Band{.06,.075},Band{.075,.1},Band{.1,.13},Band{.13,.16},Band{.16,.18}})s.run();
}
