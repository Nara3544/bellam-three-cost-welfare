#pragma once
#include "atlas.hpp"
#include "pathcover.hpp"
namespace sweep {
// All published endpoints below are exact thousandths.
inline I mm(int a,int b){
 return I(a,b)/1000;
}
inline void within(I v,int a,int b){
 I x=v*1000;
 if(x.l<a||x.h>b){x.print("out_of_band");printf("target [%d,%d]\n",a,b);fflush(stdout);fail("tube inclusion");}
}
inline void test(const Pool&x,bool small){
 need(x.count>0,"no survivors");
 const auto&z=x.out;
 if(small){
   within(z[0],66,84);within(z[1],534,575);within(z[2],4030,4275);
   within(z[4],240,376);within(z[5],635,771);within(z[6],0,187);
   within(x.ratio,1000,5100);
   within(x.R,59,77);within(x.A,556,588);within(x.K,3984,4106);
   within(x.range[1],240,768);within(x.range[6],240,481);within(x.range[12],-500,391);
 }else{
   within(z[0],73,94);within(z[1],503,556);within(z[4],293,345);within(z[5],618,707);
   within(x.ratio,1100,4400);
   within(x.R,65,72);within(x.A,567,582);within(x.K,4007,4060);
   within(x.range[6],270,470);within(x.range[12],-500,370);
 }
}
inline void test(const Tube&x){
 test(x,false);
 within(x.first,282,323);within(x.last,691,739);within(x.xlimit,0,180);
}
inline Pool small_box(){
 Pool t{};
 t.count=1;t.out[0]=mm(66,84);t.out[1]=mm(534,575);t.out[2]=mm(4030,4275);t.out[3]={0,(I(1)/20).h};
 t.out[4]=mm(240,376);t.out[5]=mm(635,771);t.out[6]=mm(0,187);
 t.ratio=mm(1000,5100);t.R=mm(59,77);t.A=mm(556,588);t.K=mm(3984,4106);
 for(auto&i:t.lines)i=ball(10);
 for(auto&i:t.range)i=ball(10);
 t.range[6]=mm(240,481);t.range[1]=mm(240,768);t.range[12]=mm(-500,391);
 return t;
}
inline Tube large_box(){
 Tube t{};
 t.count=1;t.out[0]=mm(73,94);t.out[1]=mm(503,556);t.out[2]=mm(4180,4550);
 t.out[3]={(I(1)/20).l,(I(1)/7).h};
 t.out[4]=mm(293,345);t.out[5]=mm(618,707);t.out[6]=mm(0,180);
 t.ratio=mm(1100,4400);t.R=mm(65,72);t.A=mm(567,582);t.K=mm(4007,4060);
 t.first=mm(282,323);t.last=mm(691,739);t.xlimit=mm(0,180);
 for(auto&i:t.lines)i=ball(10);
 for(auto&i:t.sums)i=ball(10);
 for(auto&i:t.range)i=ball(10);
 t.range[6]=mm(270,470);t.range[12]=mm(-500,370);
 return t;
}
}
