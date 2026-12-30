#include "witness.hpp"
int main(){
 envcheck();
 // Each pair is (k_max - 2, upper bound in units of 1/1000). Last pair: all larger k.
 const int bands[][2]={{6,4544},{7,4482},{8,4434},{9,4402},{10,4369},{11,4342},
    {12,4318},{14,4298},{16,4266},{19,4240},{24,4211},{33,4184},{56,4146},{0,4101}};
 int first=8;
 long total=0;
 for(auto [end,cap]:bands){
  need(first>0&&(!end||first<=end+2),"activation tiling");
  I eps=I(1)/50000;
  I K=(1+I(cap)/1000)*(1-eps)/(1+eps)-1;
  int m=first-1;
  I res=m<10?short_trial(m,K):witness(m,K);
  need(res.h<0,"activation odds");
  printf("BAND k=%d..%d trial_m=%d ",first,end?end+2:0,m);
  res.print("T=");puts("");
  first=end?end+3:0;
  ++total;
 }
 need(first==0 && total==14,"missing activation tail");
 printf("PASS tilted activation caps k>=8 bands=%ld eps=1/50000\n",total);
}
