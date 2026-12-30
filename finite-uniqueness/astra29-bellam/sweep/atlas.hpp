#pragma once
#include "location.hpp"
#include "energy.hpp"
namespace sweep {
struct Atlas{
 Pool &loc;
 int tries=0,kept=0,depth=0;
 double minscore=1,mindet=1,margin=0;
 explicit Atlas(Pool&t):loc(t){need(loc.count>0,"empty localization");}
 bool trim(I&r,I&A,I&K,I&p){
   for(int i=0;i<3;i++){
     if(!r.cut(loc.R+(I(15)/100)*p)||!A.cut(loc.A-(I(47)/100)*p)||!K.cut(loc.K+(I(360)/100)*p))return false;
     for(int j=0;j<4;j++)if(!A.cut(loc.lines[j]+(j+1)*r)||!r.cut((A-loc.lines[j])/(j+1)))return false;
   }
   return true;
 }
 Cone make(I r,I A,I K,I p){
   auto z=loc.out;
   Cone b{r,A,K,p,z[4],z[5],{},{},loc.ratio,z[6].h};
   for(int i=0;i<20;i++){
      double s=Pool::slopes[i];
      b.ceil.push_back({loc.range[i].h,s});
      b.floor.push_back({loc.range[i].l,s});
   }
   return b;
 }
 bool proof(I r,I A,I K,I p,int div,int part,int verbose=0){
    ++tries;
    Corridor g(make(r,A,K,p),div);
    if(!g.ok)return false;
    Ledger d(g,verbose);d.make(part,false);
    for(auto [k,b,h,z]:std::vector<std::array<double,4>>{
      {30,.55,35,.45},{32,.50,55,.42},{27,.45,35,.4},{30,.62,40,.38},{23,.48,45,.50},
      {35,.52,67,.46},{22,.55,35,.42},{36,.68,30,.46},{28,.58,50,.42}}){
      if(d.run(z,margin,k,b,h)&&d.score>1.e-5&&d.det>1.e-6){
         kept++;
         r.print("r");A.print("A");K.print("K");p.print("p");
         printf("n=%d pieces=%d params=%g,%g,%g,%g det=%.9g score=%.9g\n",div,part,k,b,h,z,d.det,d.score);
         fflush(stdout);
         minscore=min(minscore,d.score);mindet=min(mindet,d.det);
         return true;
      }
    }
    return false;
 }
 bool cover(I r,I a,I k,I p,int level=0){
   depth=max(depth,level);
   if(!trim(r,a,k,p))return true;
   double wr=r.wid()/.0022,wa=a.wid()/.005,wp=p.wid()/.025;
   double w=max({wr,wa,wp});
   if(w<1.5){
     int n=w>.7?144:w>.4?176:220;
     int part=w>.7?7:w>.4?8:10;
     if(proof(r,a,k,p,n,part))return true;
   }
   if(level>=17){
      r.print("unresolved r");a.print("A");k.print("K");p.print("p");puts("");
      return proof(r,a,k,p,280,12,1);
   }
   if(wr>=wa&&wr>=wp){
     double h=r.mid();return cover({r.l,h},a,k,p,level+1)&&cover({h,r.h},a,k,p,level+1);
   }
   if(wa>=wp){
     double h=a.mid();return cover(r,{a.l,h},k,p,level+1)&&cover(r,{h,a.h},k,p,level+1);
   }
   double h=p.mid();return cover(r,a,k,{p.l,h},level+1)&&cover(r,a,k,{h,p.h},level+1);
 }
 bool run(int N){
   auto &x=loc.out;
   bool done=cover(x[0],x[1],x[2],x[3])&&kept>0;
   printf("%s m>=%d trials=%d leaves=%d depth=%d det=%.12g score=%.12g\n",done?"PASS":"FAIL",N,tries,kept,depth,mindet,minscore);
   return done;
 }
};
}
