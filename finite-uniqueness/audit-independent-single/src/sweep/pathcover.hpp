#pragma once
#include "band.hpp"
#include "pathbound.hpp"
namespace sweep {
struct PathCover {
 Tube&loc;
 int depth=0,kept=0,trials=0,empty=0;
 double minscore=1,mindet=1,margin=0;
 long edges=0;
 int verbose=0;
 explicit PathCover(Tube&x):loc(x){need(x.count>0,"empty time localization");}
 bool trim(I&r,I&A,I&K,I&p,I&u,I&v){
   for(int i=0;i<3;i++){
     if(!r.cut(loc.R+(I(15)/100)*p)||!A.cut(loc.A-(I(47)/100)*p)||!K.cut(loc.K+(I(360)/100)*p))return false;
     if(!p.cut((r-loc.R)/(I(15)/100))||!p.cut((loc.A-A)/(I(47)/100))||!p.cut((K-loc.K)/(I(360)/100)))return false;
     if(!u.cut(loc.first+(I(22)/100)*p)||!v.cut(loc.last-(I(60)/100)*p))return false;
     for(int j=0;j<4;j++){
       if(!A.cut(loc.lines[j]+(j+1)*r)||!r.cut((A-loc.lines[j])/(j+1)))return false;
       if(!A.cut(loc.sums[j]-(j+1)*r)||!r.cut((loc.sums[j]-A)/(j+1)))return false;
     }
   }
   return true;
 }
 Cone envelope(I r,I A,I K,I p,I u,I v){
   auto z=loc.out;
   I t=loc.ratio;
   Cone b{r,A,K,p,u,v,{},{},t,min(z[6].h,(loc.xlimit-(I(20)/100)*p).h)};
   for(int j=0;j<20;j++){
     double s=Pool::slopes[j];
     b.ceil.push_back({loc.range[j].h,s});
     b.floor.push_back({loc.range[j].l,s});
   }
   return b;
 }
 bool prove(I r,I A,I K,I p,I U,I V,int n,int deb=0){
    ++trials;
    Corridor c(envelope(r,A,K,p,U,V),n);
    if(!c.ok)return false;
    Paths s(c);
    if(!s.arcs())return false;
    if(!s.possible){++empty;return true;}
    s.build_all();edges+=s.count;
    BoundPath h(s,deb);
    for(auto [a,b,d,x,f,l,w]:std::vector<std::array<double,7>>{
      {29,.42,50,.46,1.34,.52,4},{31,.48,45,.43,1.15,.65,4.5},
      {25,.46,62,.49,1.43,.38,4.6},{35,.52,42,.42,1.2,.5,4},
      {24,.35,55,.4,1.4,.68,4.5},{20,.48,38,.5,1.34,.44,3.8},
      {23,.56,28,.48,.93,.85,4.6},{38,.60,40,.45,1.45,.60,4.1}}){
        h.bias=f;h.lip=l;h.curve=w;
        if(h.check(x,a,b,d,margin)&&h.score>1.e-5&&h.det>1.e-6){
           ++kept;
           r.print("r");A.print("A");K.print("K");p.print("p");
           printf("n=%d arcs=%d params=%g,%g,%g,%g,%g,%g,%g det=%.9g score=%.9g\n",n,s.count,a,b,d,x,f,l,w,h.det,h.score);
           fflush(stdout);
           minscore=min(minscore,h.score);mindet=min(mindet,h.det);
           return true;
        }
    }
    return false;
 }
 bool cover(I r,I A,I K,I p,int level=0){
   depth=max(depth,level);
   I u=loc.out[4],v=loc.out[5];
   if(!trim(r,A,K,p,u,v))return true;
   double wr=r.wid()/.0017,wa=A.wid()/.0038,wp=p.wid()/.012;
   double w=max({wr,wa,wp});
   if(w<1.8){
     int n=w>1?82:w>.65?108:w>.34?142:184;
     if(prove(r,A,K,p,u,v,n))return true;
   }
   if(level>=20){
      if(prove(r,A,K,p,u,v,256))return true;
      r.print("unresolved r");A.print("A");K.print("K");p.print("p");u.print("U");v.print("V");puts("");
      return prove(r,A,K,p,u,v,300,1);
   }
   if(wr>=wa&&wr>=wp){
     double h=r.mid();
     return cover({r.l,h},A,K,p,level+1)&&cover({h,r.h},A,K,p,level+1);
   }
   if(wa>=wp){
     double h=A.mid();return cover(r,{A.l,h},K,p,level+1)&&cover(r,{h,A.h},K,p,level+1);
   }
   double h=p.mid();return cover(r,A,K,{p.l,h},level+1)&&cover(r,A,K,{h,p.h},level+1);
 }
 bool run(){
   const auto&x=loc.out;
   bool done=cover(x[0],x[1],x[2],x[3])&&kept>0;
   printf("%s path trials=%d leaves=%d void=%d arcs=%ld depth=%d det=%.12g score=%.12g\n",
          done?"PASS":"FAIL",trials,kept,empty,edges,depth,mindet,minscore);
   return done;
 }
};
}
