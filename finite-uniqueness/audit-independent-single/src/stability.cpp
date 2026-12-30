// Optional quantitative strengthening. It is not an input to the main uniqueness proof.
#include "traverse.hpp"
#include "spd.hpp"
#include "energy.hpp"
#include "width.hpp"
constexpr double delta=1.;
bool gainBound(I r,I A){
 // Right side of SCALAR (3) is increasing in A and decreasing in r.
 I a=A.h,y=r.l;
 I bound=a+sq(a)/4-a*y/2+sq(y)*logI(1+a/y)/2;
 return (3*bound).h<2;
}
void finite(int n){
 double target=n<12?.00014:n<32?.00029:n<80?.0006:.00095;
 int bins=n<12?48:n<21?32:n<40?20:n<80?12:6;
 Traverse t(n,target);t.run();const Mesh&z=t.out;
 need(gainBound(z.z.r,z.z.A),"G upper bound");
 Driver f(z,bins,0);
 need(f.g.setup(z.z.r,z.z.A,z.z.K)&&f.build(),"finite matrix");
 MatrixTest p(f.m);
 double safety=0;
 for(double factor:{1.25,1.125,1.0625,1.03125,1.0}){
  auto b=p.lower(factor);
  for(int i=0;i<n+2;i++)b[i][i]=b[i][i]-delta;
  if(p.check(b)){safety=factor;break;}
 }
 printf("%s m=%d target=%.6g bins=%d leaves=%ld factor=%.8g err=%.12g\n",
        safety>=1?"PASS":"FAIL",n,target,bins,t.leaf,safety,p.maxerr);
 fflush(stdout);need(safety>=1,"finite margin");
}
void uniform(){
 const int n=192;Cover c(n,2048);auto z=c.out;
 need(gainBound(z.r,z.A)&&witness(n,z.K.h).h<0,"A and K");
 Bound b(n,z.r,z.A);b=profile(b,z.K,224,8,c);
 int count=0,kept=0;double low=1;
 std::function<bool(I,I,int)> rec=[&](I r,I A,int level){
  if(!trim(r,A,c))return true;
  if(level>=3){
   Grid g(b,r,A,z.K,270,0);
   g.compute(4,2);++count;
   g.rr=g.rr-delta;g.ee=g.ee-delta;
   for(auto&o:g.s)for(auto&p:o.pieces)p.c.e=p.c.e-delta;
   Proof test(g,0);
   if(test.run(g,.055)&&test.score>.003){
    low=min(low,test.score);++kept;return true;
   }
   if(level>=13){r.print("r");A.print("A");puts("");return false;}
  }
  if(2.5*r.wid()>A.wid()){
   double m=r.mid();return rec(I(r.l,m),A,level+1)&&rec(I(m,r.h),A,level+1);
  }
  double m=A.mid();return rec(r,I(A.l,m),level+1)&&rec(r,I(m,A.h),level+1);
 };
 bool ok=rec(z.r,z.A,0)&&kept>0;
 printf("%s m>=192 checks=%d leaves=%d pivot=%.12g\n",ok?"PASS":"FAIL",count,kept,low);
 fflush(stdout);need(ok,"uniform margin");
}
int main(int argc,char**argv){
 envcheck();printf("Hessian lower bound delta=%.17g\n",delta);
 int a=argc>=2?atoi(argv[1]):7,b=argc>=3?atoi(argv[2]):192;
 need(7<=a&&a<=b&&b<=192,"range");
 for(int n=a;n<=b;n++)if(n<192)finite(n);else uniform();
 printf("PASS quantitative check m=%d..%d%s\n",a,b,b==192?"+":"");
}
