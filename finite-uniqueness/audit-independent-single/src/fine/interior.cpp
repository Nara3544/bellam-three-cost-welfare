#include "compare.hpp"
using namespace fine;
struct Compare{
 I k,b;
 bool major;
 long long nodes=0,excluded=0,covered=0,all=0,good=0;
 int maxdepth=0,peak=0;
 double diag=1e10,margin=1e10;
 Compare(I kk,I bb,bool mode):k(kk),b(bb),major(mode){}
 bool prove(I r,I L,int n){
  Params z(A(r,0),A(L,1),k,b);
  I d=z.len.range()/n;
  if(d.l<=0)return false;
  I y=0,p=1;
  double low=1e10,eta=1e10;
  for(int i=0;i<n;i++){
   I g,h;all++;
   if(!z.bound(I(i,i+1)/n,g,h,major))return false;
   low=min(low,h.l);
   I c=.25-sq(I(g.mag()));
   I x=sq(d)*c;
   if(x.mag()>.5)return false;
   I a=I(.9,1.1),e=a;
   for(int j=6;j>=1;j--){a=1+a*x/((2*j-1)*(2*j));e=1+e*x/((2*j+1)*(2*j));}
   I w=a*y+d*e*p,v=a*p+c*d*e*y;
   if(w.l<=0)return false;
   I lo=v/w;
   I gap=lo-(.5+g);
   if(i)gap=hull(gap,p-(.5+g));
   if(gap.l<=0)return false;
   eta=min(eta,gap.l);
   p=lo.l;y=1;
  }
  diag=min(diag,low);margin=min(margin,eta);good+=n;peak=max(peak,n);
  return true;
 }
 void cover(I r,I l,int dep=0){
  nodes++;maxdepth=max(maxdepth,dep);
  if((l.h-I(63)/200-.5*r).h<0||(l.h-I(27)/100-I(73)/100*r).h<0||
      ((1+I(r.h))*(expI(l.l)-1)-l.l-I(109)/25*r.h).l>0){
   excluded++;return;
  }
  double u=r.wid()/r.l,v=l.wid()/l.l;
  double w=max(u,v);
  int n=major?60:96;
  if(w<.023)n=major?88:128;
  if(w<.012)n=major?128:160;
  if(w<.006)n=224;
  if(w<.003)n=288;
  if(w<.0015)n=384;
  if(w<.00075)n=512;
  if(w<.000375)n=768;
  if(w<.0001875)n=1024;
  if(w<.00009)n=1536;
  if(w<.000045)n=2048;
  if(w<.00002)n=3072;
  if(w<.05&&prove(r,l,n)){
   covered++;return;
  }
  if(dep>=45){
   r.print("r");l.print("L");puts("");std::fflush(stdout);fail("uncovered potential");
  }
  if(u>v){
   cover({r.l,r.mid()},l,dep+1);cover({r.mid(),r.h},l,dep+1);
  }else{
   cover(r,{l.l,l.mid()},dep+1);cover(r,{l.mid(),l.h},dep+1);
  }
 }
 void run(){
  for(int i=0;i<16;i++){
    double a=(I(9)/500).l,b=41./128;
    auto knot=[&](int j){return j==0?a:j==16?b:a+(b-a)*j/16.;};
    cover({knot(i),knot(i+1)},{(I(7)/20).l,(I(11)/10).h});
    printf("band %d covered %lld tested %lld peak %d\n",i+1,covered,all,peak);
    std::fflush(stdout);
  }
  need(nodes+16==2*(covered+excluded),"binary coverage");
  printf("PASS shape K %.6f beta %.8f major %d nodes %lld discarded %lld kept %lld depth %d peak %d cells %lld tested %lld h %.8g gap %.8g\n",k.mid(),b.mid(),major,nodes,excluded,covered,maxdepth,peak,good,all,diag,margin);
  std::fflush(stdout);
 }
};
int main(int argc,char**argv){
 envcheck();
 int which=argc>1?atoi(argv[1]):0;
 need(which>=0&&which<=4,"mode number");
 int n=0;
 for(I k:{I(403)/100,I(109)/25})for(bool mode:{true,false}){
  n++;if(which==0||which==n)Compare(k,mode?I(0):I(114)/125,mode).run();
 }
}
