// Re-evaluate the accepted curvature leaves with the inequalities in PROOF.md.
// No call to the search, trimming, localization, atlas or path-cover routines.
#include "pathbound.hpp"
#include <iostream>
#include <string>
using namespace sweep;
static I thousand(int l,int h){return I(l,h)/1000;}
static double readbits(){
  U64 bits=0;
  need(bool(std::cin>>bits),"bad bit pattern");
  double x=std::bit_cast<double>(bits);
  need(std::isfinite(x)&&0<=x&&x<200,"non-finite or invalid number");
  return x;
}
static I readbox(){
  double a=readbits(),b=readbits();
  return I(a,b);
}
static Cone readcone(bool large){
 I r=readbox(),A=readbox(),K=readbox(),p=readbox();
 I U=large?thousand(293,345):thousand(240,376);
 I V=large?thousand(618,707):thousand(635,771);
 I ratio=large?thousand(1100,4400):thousand(1000,5100);
 I X=large?thousand(0,180):thousand(0,187);
 if(large){
   need(U.cut(thousand(282,323)+22*p/100),"U");
   need(V.cut(thousand(691,739)-60*p/100),"V");
   X.high((thousand(0,180)-20*p/100).h);
 }
 Cone cone{r,A,K,p,U,V,{},{},ratio,X.h};
 auto line=[&](double slope,int a,int b){
    I t=thousand(a,b);cone.ceil.push_back({t.h,slope});cone.floor.push_back({t.l,slope});
 };
 if(large){
   line(.75,270,470);line(2,-500,370);
 }else{
   line(0,240,768);line(.75,240,481);line(2,-500,391);
 }
 return cone;
}
int main(int argc,char **argv){
 envcheck();
 int N=0,G=0;
 need(argc==2,"choose a region");
 bool large=std::string(argv[1])=="large";
 need(large||std::string(argv[1])=="small","bad region");
 need(bool(std::cin>>N)&&N>=1&&N<100000,"bad leaf count");
 double mind=1,mins=1;
 for(int j=0;j<N;++j){
   auto box=readcone(large);
   int n=0,parts=0;
   need(bool(std::cin>>n>>parts)&&n>=10&&n<=1000,"bad quadrature");
   double kappa=readbits(),L=readbits(),k0=readbits(),lambda=readbits();
   double bias=readbits(),lip=readbits(),curve=readbits();
   Corridor c(box,n);
   need(c.ok,"corridor");
   double s=0,d=0;
   if(large){
     Paths g(c);
     need(g.arcs()&&g.possible,"no paths");
     g.build_all();
     BoundPath h(g);h.bias=bias;h.lip=lip;h.curve=curve;
     need(h.check(lambda,kappa,L,k0,1),"path bound");
     s=h.score;d=h.det;
     G+=g.count;
   }else{
     need(parts>0&&parts<=100,"invalid pieces");
     Ledger h(c);h.make(parts);
     h.bias=bias;h.lip=lip;h.curve=curve;
     need(h.run(lambda,1,kappa,L,k0),"strip bound");
     s=h.score;d=h.det;
     for(auto &v:h.spans)G+=int(v.size());
   }
   need(s>0&&d>0,"not positive");
   mins=min(mins,s);mind=min(mind,d);
 }
 std::string extra;
 need(!(std::cin>>extra)&&std::cin.eof(),"extra data");
 printf("PASS direct %s leaves=%d local=%d margin=1 det=%.12g score=%.12g\n",argv[1],N,G,mind,mins);
}
