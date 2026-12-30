#pragma once
#include "phase.hpp"
namespace sweep {
// Hull of linear conditions at all survivors for a whole parameter band.
struct Tube:Pool{
 I first{},last{},xlimit{};
 I sums[4]{};
 void add(const Window&w,const Phase&d){
  auto put=[&](I&x,I y){x=count?hull(x,y):y;};
  I lo=w.V/(w.r+w.A-w.p*w.V),hi=w.U/w.r;if(lo.l>hi.h)return;
  put(ratio,join(lo,hi));
  put(R,w.r-(I(15)/100)*w.p);put(A,w.A+(I(47)/100)*w.p);put(K,w.K-(I(360)/100)*w.p);
  put(first,w.U-(I(22)/100)*w.p);put(last,w.V+(I(60)/100)*w.p);put(xlimit,w.X+(I(20)/100)*w.p);
  for(int l=0;l<20;l++){
     double a=slopes[l];I h=w.U;
     for(auto&s:d.u)if(s.live)h=hull(h,s.w-a*s.pre);
     put(range[l],h);
  }
  auto z=w.get();
  for(int i=0;i<M;i++)out[i]=count?hull(out[i],z[i]):z[i];
  for(int i=0;i<4;i++){
    put(lines[i],w.A-(i+1)*w.r);put(sums[i],w.A+(i+1)*w.r);
  }
  ++count;
 }
 void report()const{
   print();
   first.print("first");last.print("last");xlimit.print("xlimit");puts("");
   for(int i=0;i<4;i++)sums[i].print("sum");
   puts("");fflush(stdout);
 }
};
struct Wide{
 I param;
 Tube pool;
 long boxes=0,probes=0,updates=0,initials=0,inside=0;
 double tol=.003;
 int n=37,verbose=0;
 bool shallow(Window &z){
    I r=z.r,A=z.A,p=z.p,X=z.X,Q=r+A,K=z.K,x=p*X,u=p*z.U,v=p*z.V;
    I y=A+x;
    if(Q.h>1||(A-v).l<=0)return true;
    I h=1+hc(r,Q)+p*z.H;
    if(!h.cut(1+hbound(r,A,Q,x,v,u/r,u)))return false;
    I e=pos(A-u-(r+u)*hbound(r+u,A-u,Q,x,v,u/r,u));
    I dr=join((1+inv(r.h))*(expI(I(A.l)+x.l)-1-A.l)+A.l,
              (1+inv(r.l))*(expI(I(A.h)+x.h)-1-A.h)+A.h);
    I b=u/r;
    I sigma(expI(-y+u).l,1);
    I C=h*expI(y)*r/((1-u)*(1+e))+dr*(1-e/(1+e)*(1-inv(sq(1+b*sigma))));
    if(C.l>0&&!z.U.cut(r*(K/C-1)/p))return false;
    I zeta=p*(sq(z.U-A)+sq(z.V-A)+p*sq(z.U+z.V-2*A)/(1-2*p));
    if(!z.X.low((sq(A)*(.5+p*A/3+sq(p*A)/4)+zeta*.5).l))return false;
    return z.order();
 }
 bool tight(const Window&b,const Phase&d){
    I p=b.p;
    if(!I(.065,.072).has(b.r-(I(15)/100)*p)||!I(.567,.582).has(b.A+(I(47)/100)*p)||
       !I(4.007,4.06).has(b.K-(I(360)/100)*p)||!I(.282,.323).has(b.U-(I(22)/100)*p)||
       !I(.691,.739).has(b.V+.6*p)||(b.X+.2*p).h>.187)return false;
    for(auto &s:d.u)if(s.live){
       if((s.w-.61*s.pre).l<.275||(s.w-.62*s.pre).h>.53||(s.w-1.35*s.pre).h>.425)return false;
    }
    return true;
 }
 Wide(I a):param(a){}
 void pre(Chamber b,int depth=0){
    ++initials;
    need(depth<50,"sweep initial depth");
    if(!b.band(7,false))return;
    if(b.A.wid()>.03||b.r.wid()>.006){
      Chamber c=b;
      if(b.A.wid()>=5*b.r.wid())c.A.l=b.A.h=b.A.mid();else c.r.l=b.r.h=b.r.mid();
      pre(b,depth+1);pre(c,depth+1);
      return;
    }
    ++inside;
    Window z(b.r,b.A,b.K,param);
    explore(z,0,nullptr);
 }
 void explore(Window z,int depth,const Phase* parent){
   ++boxes;
   if(verbose&&boxes%2000==0)fprintf(stderr,"nodes %ld probes %ld updates %ld kept %ld r %.4g A %.4g p %.4g\n",boxes,probes,updates,pool.count,z.r.mid(),z.A.mid(),z.p.mid());
   need(depth<70,"sweep inner depth");
   if(!quick(z,2)||!shallow(z))return;
   auto width=[&](){return max({4*z.r.wid(),z.A.wid(),2*z.p.wid()});};
   bool fine=(width()<=.023&&(z.r+z.A).h<=1&&(z.A-z.p*z.V).l>0);
   auto fork=[&](const Phase*t){
     double wr=4*z.r.wid(),wa=z.A.wid(),wp=2*z.p.wid();
     Window y=z;
     if(wa>=wr&&wa>=wp)y.A.l=z.A.h=z.A.mid();
     else if(wr>=wp)y.r.l=z.r.h=z.r.mid();else y.p.l=z.p.h=z.p.mid();
     explore(z,depth+1,t);explore(y,depth+1,t);
   };
   if(!fine){fork(parent);return;}
   ++probes;
   Phase p=parent?*parent:Phase(z,n);
   int rounds=parent?3:5;
   for(int j=0;j<rounds;j++){
     ++updates;
     if(!p.update(z,2))return;
   }
   if(tight(z,p)){pool.add(z,p);return;}
   if(width()>tol){fork(&p);return;}
   for(int j=0;j<12;j++){
      ++updates;
      if(!p.update(z,3))return;
   }
   if(!tight(z,p)){
     if(z.p.wid()>1.e-5){
        Window y=z;y.p.l=z.p.h=z.p.mid();explore(z,depth+1,&p);explore(y,depth+1,&p);return;
     }
     if(z.U.wid()>.072){
        Window y=z;y.U.l=z.U.h=z.U.mid();explore(z,depth+1,&p);explore(y,depth+1,&p);return;
     }
     if(width()>.0004){fork(&p);return;}
     if(z.K.wid()>.006){
        Window y=z;y.K.l=z.K.h=z.K.mid();explore(z,depth+1,&p);explore(y,depth+1,&p);return;
     }
   }
   pool.add(z,p);
 }
 void run(){
   pre(broad_start(7,false));
   param.print("range");
   printf("phase n=%d tol=%.5g coarse=%ld enters=%ld nodes=%ld probes=%ld updates=%ld kept=%ld\n",n,tol,initials,inside,boxes,probes,updates,pool.count);
   pool.report();
 }
};
}
