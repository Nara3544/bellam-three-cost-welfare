#pragma once
#include "gates.hpp"
#include <functional>
struct Cover{
 Chamber out{};
 static constexpr double M[]={1.,2.,3.,4.};
 std::array<I,sizeof(M)/sizeof(double)> lines{};
 long count=0,leaf=0;
 Cover(int M,int div,bool finite=false){
  std::function<void(Chamber)> rec=[&](Chamber b){
   ++count;if(!b.band(M,finite))return;
   if(b.A.wid()>1./div||b.r.wid()>1./(5*div)){
    Chamber c=b; if(b.A.wid()>=5*b.r.wid()){c.A.l=b.A.h=b.A.mid();}else{c.r.l=b.r.h=b.r.mid();}
    rec(b);rec(c);return;
   }
   for(int i=0;i<3;i++)if(!b.band(M,finite))return;
   auto upd=[&](I&x,I y){x=leaf?hull(x,y):y;};
   #define F(f) upd(out.f,b.f)
   F(r);F(A);F(Q);F(x);F(K);F(u);F(v);F(h);F(bet);F(Dmax);
   #undef F
   for(size_t i=0;i<lines.size();i++)upd(lines[i],b.A-Cover::M[i]*b.r);
   ++leaf;
  };
  rec(start(M,finite));
  printf("m%s%d boxes %ld kept %ld ",finite?"=":">=",M,count,leaf);
  out.r.print("r");out.A.print("A");out.Q.print("Q");out.x.print("x");out.K.print("K");out.u.print("u");out.v.print("v");out.h.print("h");out.bet.print("beta");out.Dmax.print("D");puts("");
  need(leaf>0,"empty cover");
  for(size_t i=0;i<lines.size();i++)printf(" A-%g r=[%.4f,%.4f]",Cover::M[i],lines[i].l,lines[i].h);puts("");
 }
};
