#include "collective.hpp"
using namespace cert;
int main(){
 double q,Q;
 while(scanf("%la %la",&q,&Q)==2){
   require(q>0&&q<=Q&&Q<.75,"test coordinates");
   for(I x:{logi(q),expi(q),expi(-q),EiL(q),tab.ex(q),tab.lx(q),tab.hc(q,Q),uc(q,Q)})
     printf("%a %a ",x.l,x.h);
   puts("");
 }
}
