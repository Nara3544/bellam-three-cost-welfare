#pragma once
#include "station_base.hpp"
#include "panels.hpp"
#include "quick.hpp"
namespace sweep {
struct Pool{
 inline static constexpr double slopes[]={-.5,0,.25,.375,.5,.625,.75,.875,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3,4,5,6};
 std::array<I,20> range{};
 I ratio{},R{},A{},K{};

 long count=0;
 Point out{};
 std::array<I,4> lines{};
 void add(const Window&w,const Density&d){
  auto put=[&](I&x,I y){x=count?hull(x,y):y;};
  I lo=w.V/(w.r+w.A-w.p*w.V),hi=w.U/w.r;if(lo.l>hi.h)return;put(ratio,join(lo,hi));
  put(R,w.r-(I(15)/100)*w.p);put(A,w.A+(I(47)/100)*w.p);put(K,w.K-(I(360)/100)*w.p);
  for(int l=0;l<20;l++){
    double a=slopes[l];I a0=w.U;
    for(int i=0;i<d.n;i++){
      I t=I(i,i+1)/d.n,v=d.width[i];
      if(!v.cut(I(w.U.l,w.V.h)))continue;
      if(!t.high((1-w.p*w.V/w.A).h))continue;
      a0=hull(a0,v-a*w.A*t);
    }
    put(range[l],a0);
  }
  auto z=w.get();
  for(int i=0;i<M;i++)out[i]=count?hull(out[i],z[i]):z[i];
  for(int i=0;i<4;i++){I y=w.A-(i+1)*w.r;lines[i]=count?hull(lines[i],y):y;}
  ++count;
 }
 void print()const{
  const char*tags[M]={"r","A","K","p","U","V","X","H","G","B","J2","J3"};
  for(int i=0;i<M;i++)out[i].print(tags[i]);
  puts("");
  ratio.print("ratio");R.print("R");A.print("A");K.print("K");puts("");
  for(int j=0;j<20;j++)printf(" %g[%g,%g]",slopes[j],range[j].l,range[j].h);
  puts("");fflush(stdout);
 }
};
struct Search{
 int N,limit;
 long coarse=0,hand=0,boxes=0,fine=0;
 Pool school;
 int sub=0,refined=0;
 double tol=.006;
 Search(int n,int maxres):N(n),limit(maxres){}
 void initial(Chamber b,int depth=0){
  need(depth<50,"excessive predepth");
  ++coarse;
  if(!b.band(N,false))return;
  if(b.A.wid()>.025||b.r.wid()>.005){
   Chamber c=b;
   if(b.A.wid()>=5*b.r.wid()){c.A.l=b.A.h=b.A.mid();}else{c.r.l=b.r.h=b.r.mid();}
   initial(b,depth+1);initial(c,depth+1);
   return;
  }
  if(!b.band(N,false))return;
  ++hand;
  Window z(b.r,b.A,b.K,I(0,(I(1)/N).h));
  work(z,0);
 }
 void work(Window z,int depth){
  ++boxes;
  need(depth<60,"excessive interior depth");
  if(!quick(z,3))return;
  auto width=[&](){return max({5*z.r.wid(),z.A.wid(),1.25*z.p.wid()});};
  double w0=width();
  bool tight=w0<=.017&&(z.r+z.A).h<=1;
  Density d(tight?limit:1);
  if(tight){
    ++fine;
    int passes=5;
    for(int i=0;i<passes;i++){
      if(i&&!z.basic())return;
      if(!d.run(z)||!Panels(z,d).apply(z))return;
    }
  }
  if(width()>(tight?.019:.017)||(z.r+z.A).h>1){
   double wr=5*z.r.wid(),wa=z.A.wid(),wp=1.25*z.p.wid();
   Window y=z;
   if(wa>=wr&&wa>=wp)y.A.l=z.A.h=z.A.mid();
   else if(wr>=wp)y.r.l=z.r.h=z.r.mid();else y.p.l=z.p.h=z.p.mid();
   work(z,depth+1);work(y,depth+1);return;
  }
  if(!tight){work(z,depth+1);return;}
  if(tol>=.017)school.add(z,d);else improve(z,d,0);
 }
 void improve(Window z,const Density&parent,int depth){
  ++sub;need(depth<48,"depth secondary");
  if(!quick(z,4))return;
  double wr=4*z.r.wid(),wa=z.A.wid(),wp=1.5*z.p.wid();
  if(max({wr,wa,wp})>tol){
    Window y=z;
    if(wa>=wr&&wa>=wp)y.A.l=z.A.h=z.A.mid();
    else if(wr>=wp)y.r.l=z.r.h=z.r.mid();else y.p.l=z.p.h=z.p.mid();
    improve(z,parent,depth+1);improve(y,parent,depth+1);return;
  }
  ++refined;
  Density d(2*limit);
  for(int i=0;i<d.n;i++)d.width[i]=parent.width[i/2];
  for(int i=0;i<4;i++){
    if(!d.run(z)||!Panels(z,d).apply(z)||!z.basic())return;
  }
  school.add(z,d);
 }
 void run(){
  initial(broad_start(N,false));
  printf("sweep N=%d n=%d coarse=%ld sent=%ld interior=%ld fine=%ld kept=%ld\n",N,limit,coarse,hand,boxes,fine,school.count);
  printf("secondary %d finely resolved %d\n",sub,refined);
  school.print();
 }
};
}
