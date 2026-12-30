// Emit binary endpoints for the rational differentiation tests.
#include "direct.hpp"
void put(I x){printf(" %a %a",x.l,x.h);}
int main(){
 envcheck();
 int m;
 while(scanf("%d",&m)==1){
  need(2<=m&&m<=6,"test count");
  direct::V x{};
  for(int i=0;i<=m+1;i++){
   int y;need(scanf("%d",&y)==1,"test data");x[i]=y/256.;
  }
  auto z=direct::Tree(m,x).total();
  put(z.f);
  for(int i=0;i<m+2;i++){
   put(z.d[i]);
   for(int j=0;j<m+2;j++)put(z.H[i][j]);
  }
  puts("");
 }
}
