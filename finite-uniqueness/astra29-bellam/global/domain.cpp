#include "aggregate.hpp"
using namespace allstation;
struct Search {
 Position pos;
 int low;
 long nodes=0,cert=0,leaves=0;
 int depth=0;
 bool inside(const Tuple& a,const Bounds& x){
  auto [r,A,t,u,v,h]=a;
  if(!low)return r.l>=.0091&&r.h<=.5599&&A.l>=.2401&&A.h<=.9299&&t.h<=.4199
    && x.K.h<=8.9999&&h.h<=6.9999&&x.CoverK.l>=.1501&&(A+x.X).h<=1.0999
    && x.b.l>(((r+A)/4)*(sq(A)/2+sq(t)*pospart(A-.5))).h;
  return r.l>=.0151&&r.h<=.3999&&A.l>=.2701&&A.h<=.8999&&t.h<=.3199
    &&x.K.h<=7.499&&(t/r).h<16&&(x.K*t*logI(1+A/r)).h<7.9;
 }
 void visit(Tuple a,int d=0){
  ++nodes;depth=max(depth,d);Bounds x;
  if(!reduce(a,x,pos,low)){++leaves;return;}
  if(inside(a,x)){++leaves;++cert;return;}
  need(d<65,"global enclosure not proved");
  auto [r,A,t,u,v,h]=a;
  double c[]={.01+r.l,.62,.8,.12+u.l,.32,5+h.l};
  int k=-1;double width=-1;
  for(int i=0;i<6;i++){
   if((i==3&&pos==first)||(i==4&&pos==last))continue;
   if(a[i].wid()/c[i]>width){width=a[i].wid()/c[i];k=i;}
  }
  double p=(k==0&&r.h>4*r.l)?std::sqrt(r.h*r.l):a[k].mid();
  need(k>=0&&p>a[k].l&&p<a[k].h,"positive subdivision");
  Tuple b=a;b[k].h=p;a[k].l=p;
  visit(b,d+1);visit(a,d+1);
 }
 void run(){
  visit({I(.0000009,1.5),I(.0999,2),I(0,.5),I(0,.5),I(0,.5),I(0,300)});
  need(cert>0&&2*leaves==nodes+1,"cover");
  printf("PASS ordered=%d position=%d nodes=%ld leaves=%ld inside=%ld depth=%d\n",
         int(low>0),int(pos),nodes,leaves,cert,depth);
 }
};
int main(){
 envcheck();
 for(Position p:{first,last,middle})Search{p,0}.run();
 Search{last,2}.run();
}
