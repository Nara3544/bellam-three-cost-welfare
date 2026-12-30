// Diagnostic interface for the exact Python test. This program never certifies a sign.
#include "bend.hpp"
double readval(){
 double x;
 need(scanf("%lf",&x)==1&&std::isfinite(x),"bend test input");
 return x;
}
int main(){
 envcheck();int apps;
 while(scanf("%d",&apps)==1){
  I q=readval(),u=readval(),v=readval(),w=readval(),K=readval(),U=readval(),Ch=readval();
  I c0=readval(),c1=readval(),c2=readval(),r(0,1);
  I f=c0+r*(c1+c2*r),df=c1+2*c2*r;
  I a=0,b=0,c=0,d=0;double tmax=0;
  for(int i=0;i<apps;i++){
   I t=readval(),p=readval();
   a=a+p;b=b+p*t;c=c+p*sq(t);d=d+p*cube(t);
   tmax=max(tmax,t.h);
  }
  bend::Test z{q,u,v,w,K,U,f,df,Ch,inv(v)-inv(w),inv(u)-inv(v),{a,b,c,d,tmax}};
  for(I x:z.coefficients())printf(" %a %a",x.l,x.h);
  puts("");
 }
}
