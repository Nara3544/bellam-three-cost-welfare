// Test the moment and row envelopes at chosen affine meshes.
// We supply the true m*a here, without using the stationarity conditions.
#include "flow.hpp"
void emit(I x){printf(" %a %a",x.l,x.h);}
int main(){
 envcheck();int m;
 while(scanf("%d",&m)==1){
  double rr,aa,kk,dd;need(scanf("%lf%lf%lf%lf",&rr,&aa,&kk,&dd)==4,"mesh input");
  I r=rr,A=aa,K=kk,amp=dd,step=2*amp/(m*(m-1)),a1=(A-amp)/m;
  Bound bd(m,r,A);
  Flow g(bd,r,A,K,I(1)/m,330);
  for(int i=0;i<g.count;i++){
   I u=sq(a1)+2*step*pospart(g.s[i].q-r)+I(0,m-1)*sq(step);
   g.alpha[i]=m*root(u);
  }
  g.aFirst=m*a1;g.aLast=A+amp;g.defects();
  for(I v:{g.x1,g.xi1,g.gamma1,g.rc1,g.D1})emit(v);
  puts("");
  for(int j=0;j<=m;j++){
   I q=cap(r+j*a1+step*(j*(j-1)/2),hull(r,g.Q));
   for(auto *vec:{&g.Ef,&g.Df,&g.Uf})emit(g.idx(*vec,q));
   puts("");
  }
 }
}
