#include "traverse.hpp"
#include "spd.hpp"
int main(int argc,char**argv){
 envcheck();
 int a=argc>1?std::atoi(argv[1]):7,b=argc>2?std::atoi(argv[2]):a;
 need(7<=a&&a<=b&&b<=319,"finite range");
 for(int n=a;n<=b;n++){
  double target=argc>3?std::atof(argv[3]):n<12?.00014:n<32?.00029:n<80?.0006:.00095;
  int bins=argc>4?std::atoi(argv[4]):n<12?48:n<21?32:n<40?20:n<80?12:6;
  need(bins>=1&&bins<1000&&target>0&&target<.1,"finite parameters");
  Traverse t(n,target); t.run();
  const Mesh &z=t.out;
  I ci=z.c[0];for(auto c:z.c)ci=hull(ci,c);
  I first=n*z.a.front(),last=n*z.a.back();
  need((6*ci).l>1 && (6*ci).h<5 && (5*first).l>1 && (5*first).h<2 &&
       (2*last).l>1 && (5*last).h<4,"shape bounds");
  Driver f(z,bins,0);
  need(f.g.setup(z.z.r,z.z.A,z.z.K),"segment setup");
  need(f.build(),"matrix construction");
  MatrixTest p(f.m);
  double factor=0;
  for(double d:{1.4,1.25,1.1,1.01,1.0})if(p.prove(d)){factor=d;break;}
  need(factor>=1,"matrix positivity");
  double ra=0,rq=0;for(int j=0;j<n;j++){ra=max(ra,z.a[j].wid()/z.a[j].mid());rq=max(rq,z.q[j].wid()/z.q[j].mid());}
  printf("PASS m=%d k=%d target=%.6g bins=%d boxes=%ld+%d leaves=%ld depth=%d steps=%ld factor=%g rel_a=%.6g rel_q=%.6g ",n,n+1,target,bins,t.nodes,t.calls,t.leaf,t.maxdepth,t.iter,factor,ra,rq);
  printf("err=%.9g ",p.maxerr);ci.print("c=");first.print("ma1=");last.print("mam=");z.z.r.print("r=");z.z.A.print("A=");z.z.K.print("K=");puts("");fflush(stdout);
 }
 printf("PASS m=%d..%d count=%d\n",a,b,b+1-a);
}
