// Compare the actual matrix routine with an independent rational two-jet expansion.
// The five elementary functions are treated as independent formal values here.
#include "wide/pair.hpp"
using namespace wide;
int main(){
 envcheck();
 for(int n=1;n<=32;++n){
   A r(I(n+3)/128),B(I(n+1)/64),a(I((3*n)%14)/64),b(I(14+(n%6))/64);
   Data d(r,B,a,b);
   d.P=I(3*n+5)/40;d.W=I(4*n+2)/53;d.logp=I(n+8)/16;d.M2=I(n+7)/83;
   d.E=I(67-n)/67;
   d.C=(1+r)/(d.E*(1-a)*(1-b));d.d=d.C-1-d.Q;
   for(int k:{403,436})for(int mode=0;mode<3;mode++){
     Pair p(d,I(k)/100);
     Matrix m=p.form(mode==0,mode==1?0.:.25);
     printf("%d %d %d",n,k,mode);
     for(int i=0;i<4;i++)for(int j=i;j<4;j++){
       I h=m[i][j].range();
       printf(" %.17g %.17g",h.l,h.h);
     }
     puts("");
   }
 }
}

