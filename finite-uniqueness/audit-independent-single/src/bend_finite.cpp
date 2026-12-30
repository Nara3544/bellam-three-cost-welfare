// Optional refinement for actual cost gaps. No Hessian is needed here.
#include "traverse.hpp"
bool check(int n,double goal){
 Traverse t(n,goal);
 t.run();
 const Mesh &m=t.out;
 Chamber z=start(n,true);
 z.r=m.z.r;z.A=m.z.A;z.K=m.z.K;
 need(z.band(n,true),"hull domain");
 Mesh u(z,n);
 need(u.init(),"hull init");
 if(t.leaf>1){
  // Rebuild every auxiliary state except intervals actually merged by Location::add.
  u.q=m.q;u.p=m.p;u.y=m.y;u.c=m.c;u.a=m.a;
 }else u=m;
 for(int k=0;k<=100;k++){
  if(k)need(u.step(true),"empty refinement");
  I values(0);
  for(int i=0;i<n-2;i++){
   I x=u.c[i]/u.q[i+1],y=u.c[i+1]/u.q[i+2],a=u.a[i];
   I gap=(y-x)/a+(x+y)*(x-1)-(y-1);
   values=i?hull(values,gap):gap;
  }
  I first=u.c.front()/u.q[1],last=u.c.back()/u.q[n-1];
  if((values*50).h<-1&&values.l>-100&&first.l>4&&(5*last).h<3){
   printf("PASS m=%d leaves=%ld goal=%.6g iter=%d ",n,t.leaf,goal,k);
   values.print("bend=");first.print("first=");last.print("last=");
   puts("");fflush(stdout);return true;
  }
 }
 return false;
}
int main(int argc,char**argv){
 envcheck();int startN=argc>1?atoi(argv[1]):7,stop=argc>2?atoi(argv[2]):191;
 need(startN>=7&&startN<=stop&&stop<=319,"bend finite range");
 for(int n=startN;n<=stop;n++){
  bool ok=false;
  for(double target:{n<21||n>155?.00075:.0003,.00018,.000085,.00004,.00002}){
   if(check(n,target)){ok=true;break;}
  }
  if(!ok){printf("FAIL m=%d\n",n);return 1;}
 }
 printf("PASS finite gaps m=%d..%d count=%d\n",startN,stop,stop+1-startN);
}
