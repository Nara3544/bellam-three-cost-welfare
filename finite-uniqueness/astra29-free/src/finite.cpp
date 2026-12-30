#include "cover.hpp"
using namespace cert;
bool check_local(const Target&u,int parts){
   for(int i=0;i<parts;i++)for(int j=0;j<parts;j++){
      auto t=u;
      t.r=u.r.l+(I(u.r.h)-u.r.l)*I(i,i+1)/parts;
      t.Q=u.Q.l+(I(u.Q.h)-u.Q.l)*I(j,j+1)/parts;
      t.q[0]=t.r;t.q[t.m]=t.Q;
      for(int l=1;l<t.m;l++)t.q[l]=t.q[l-1]+t.a[l-1];
      for(int l=t.m-1;l>0;--l)t.q[l]=cut(t.q[l],t.q[l+1]-t.a[l]);
      Tube h=t.tube();Dense d(t.m);d.compute(h);Verify v(t.m);
      for(int l=0;l<t.m+2;l++)d.A[l][l]-=I(convexity);
      if(!v.check(d))return false;
   }
   return true;
}
int main(int argc,char**argv){
 int from=argc>1?atoi(argv[1]):7,to=argc>2?atoi(argv[2]):199,step=argc>3?atoi(argv[3]):1;
 require(7<=from&&from<=to&&to<=199&&step>=1,"bounds");
 for(int m=from;m<=to;m+=step){
   Count c=m<12?Count(m,.001,.0035,.023,.006):Count(m);
   int parts=m<12?3:1;
   require(check_local(c.tgt,parts),"local Hessian");
   printf("LOCAL positive m=%d parts=%d upper=%.17g margin=%a\n",m,parts,c.tgt.cap.h,convexity);fflush(stdout);
   if(!c.run(0,1,150000))return 1;
 }
 return 0;
}
