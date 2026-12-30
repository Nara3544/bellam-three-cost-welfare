// Uniform proof for all m>=192. The old stationary cover supplies
// constraints on the trial segments. No previous curvature is used.
#include "station_end.hpp"
#include "balance.hpp"
#include "gain.hpp"
int main(){
 envcheck();
 constexpr int n=192;
 Cover c(n,512);
 tighten(c,n,32);
 auto z=c.out;
 checkGain(z.r,z.A);
 Bound b(n,z.r,z.A);b=profile(b,z.K,224,8,c);
 b.amax.print("a");b.bet.print("beta");b.sek.print("S2/A");puts("");std::fflush(stdout);
 int tries=0,ok=0,maxdepth=0;
 double det=1,score=1;
 std::function<bool(I,I,int)> check=[&](I r,I A,int depth){
  if(!trim(r,A,c))return true;
  maxdepth=max(maxdepth,depth);
  if(depth>=6){
   int div=depth<10?512:768, pieces=depth<10?5:8;
   Grid g(b,r,A,z.K,div,0);
   moment_ad::Alternate u(g,2+1./128,depth>=15?1:0);
   u.compute(pieces); ++tries;
   for(double margin:{.05,.04,.06,.03,.07}){
    u.mindet=1;u.score=0;u.loss=0;
    if(u.prove(margin)&&u.score>1.e-5){
     r.print("r");A.print("A");printf("div=%d pieces=%d margin=%.4g relative=%.9g pivot=%.9g\n",div,pieces,margin,u.mindet,u.score);
     std::fflush(stdout);++ok;
     det=min(det,u.mindet);score=min(score,u.score);
     return true;
    }
   }
   if(depth>=15){r.print("unresolved r");A.print("A");puts("");return false;}
  }
  if(r.wid()*2>A.wid()){
   double h=r.mid();return check({r.l,h},A,depth+1)&&check({h,r.h},A,depth+1);
  }
  double h=A.mid();return check(r,{A.l,h},depth+1)&&check(r,{h,A.h},depth+1);
 };
 bool valid=check(z.r,z.A,0)&&ok>0;
 printf("%s direct unnormalized T m>=192 D=10 delta=2 tested=%d leaves=%d depth=%d relative=%.12g pivot=%.12g\n",valid?"PASS":"FAIL",tries,ok,maxdepth,det,score);
 return !valid;
}
