#include "station_base.hpp"
#include "gain.hpp"
#include "objective.hpp"
#include "positive.hpp"
int main(int argc,char**argv){
 envcheck();
 int first=argc>1?std::atoi(argv[1]):7,last=argc>2?std::atoi(argv[2]):191;
 need(first>=7&&first<=last&&last<=191,"range");
 for(int n=first;n<=last;n++){
  double h=n<12?.00014:n<32?.00029:n<80?.0006:.00095;
  Traverse t(n,h);t.run();auto&z=t.out;
  checkGain(z.z.r,z.z.A);
  int bins=n<13?128:n<30?32:12;
  defect_ad::Direct direct(z.z.r,z.z.A,z.z.K,z.a,z.q,bins);
  auto M=direct.test();
  need(direct.ops.back().val.has(0),"value");
  int o=n<=8?5:n<=13?4:0;
  double gap=defect_ad::pivots(M,o);
  need(gap>.01,"direct Hessian");
  printf("PASS m=%d D=%d theta=%.9g bins=%d ops=%zu delta=2 order=%d pivot=%.12g\n",
         n,direct.D,direct.theta.h,bins,direct.ops.size(),o,gap);
  std::fflush(stdout);
 }
 printf("PASS direct unnormalized T m=%d..%d\n",first,last);
}
