// Test only. Compare two derivations of all entries in the local matrices.
// At an ordinary point, also print a lifted Hessian from the finite algorithm.
#include "objective.hpp"
#include "compact.hpp"
#include "factored.hpp"
int main(){
 envcheck();
 using namespace moment_ad;
 for(int i:{8,11,23,53,74})for(int j:{0,1,3,7}){
  I q=i/128.,a=j/1024.;
  Collected u(q,a);Variations v(q,a);
  Mat* x[]={&u.R,&u.S,&u.E,&u.F,&u.T};
  Mat* y[]={&v.R,&v.S,&v.E,&v.F,&v.T};
  for(int k=0;k<5;k++)for(int r=0;r<N;r++)for(int c=0;c<N;c++){
   auto z=cap((*x[k])[r][c],(*y[k])[r][c]);
   need(z.wid()<1.e-7,"field error");
   printf("m %d %d %d %d %d %a %a\n",i,j,k,r,c,z.l,z.h);
  }
 }
 Vec p{9./128},a;
 for(int i=5;i<=12;i++){
  a.push_back(i/128.);
  p.push_back(p.back()+a.back());
 }
 defect_ad::Direct b(p[0],68./128,17./4,a,p,256);
 auto H=b.hessian(a.size()+2);
 auto emit=[](I x){printf("%a %a\n",x.l,x.h);};
 printf("f %d ",b.D);emit(b.ops.back().val);
 for(size_t i=0;i<H.size();i++){
  printf("g %zu ",i);emit(b.ops[i].adj);
  for(size_t j=0;j<H.size();j++){
   printf("h %zu %zu ",i,j);emit(H[i][j]);
  }
 }
}
