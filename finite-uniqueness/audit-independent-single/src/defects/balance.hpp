#pragma once
#include "moments.hpp"
#include "compact.hpp"
namespace moment_ad {
enum Idx{LL,UU,RM,EM,BH,BM,AH,AM,AX,TOTAL};
using Costs=std::array<I,TOTAL>;
struct Span{
 I a,q;
 int end;
 Square raw;
 Costs line[2];
 V r,s;
 Costs evaluate(const Square&m)const{
  Costs z{};
  for(int k=0;k<=BH;k++)z[k]=m.dual(line[0][k],line[1][k]);
  for(int j=3;j<G;j++)z[BM].h=max(z[BM].h,m.dual(r[j],s[j]).h);
  z[AH]=m.dual(line[0][AH],line[1][AH]);
  z[AM]=m.dual(line[0][AM],line[1][AM]);
  z[AX]=m.dual(line[0][AX],line[1][AX]);
  return z;
 }
};
struct Alternate {
 Grid&g;States st;
 I h,ell,cr,ce,Tr,Te,rr,re,ee;
 I loss{},base;
 int verbose;
 double mindet=1,score=0;
 std::vector<std::vector<Span>> spans;
 explicit Alternate(Grid&x,double margin,int v=0):g(x),st(x),base(margin),verbose(v),spans(x.count){
  I r=g.r,Q=g.Q,C=g.C,K=g.K,d=g.d;
  h=g.h+ball(States::tail);ell=(1+Q)/r-h;
  I t=r/(1+r),dr=-C*t,dm=d-K*r;
  cr=dr+dm; ce=C-1;
  I b=st.response(r)+ball(States::tail);
  Tr=-C*h*t-C*ell;Te=C*(h+b);
  rr=C*h*(sq(t)-inv(sq(1+r)))+dm*((1+Q)/sq(r)-ell)+K*ell-2*dr*ell-base;
  re=-C*h*t-dm/r-ce*ell+cr*b;
  ee=C*h-st.lambdaQ/sq(Q)+2*ce*b-base;
  if(verbose){
   g.r.print("r");g.A.print("A");g.K.print("K");g.d.print("d");
   st.levels.back().dLambda.print("Dlam");st.levels.back().dMu.print("Dmu");puts("");
   rr.print("RR");re.print("RE");ee.print("EE");b.print("W");puts("");
  }
 }
 void compute(int splits){
  for(int i=0;i<g.count;i++){
   auto&o=g.s[i];
   auto layer=st.levels[i];
   Mult l{g.K,layer.lambda,layer.dLambda},u{0,layer.mu,layer.dMu};
   for(int k=0;k<splits;k++){
    I a=cap(o.a,(I(o.a.h)*I(k,k+1))/splits),q=o.q;
    if((q+a).l>g.Q.h)continue;
    I z=g.after(q,a);int end=g.endcell(z.h);
    V y{},w{};st.moments(i,z,end,y,w);
    Collected p(q,a);
    Span b{};
    b.a=a;b.q=q;b.end=end;
    b.raw={g.C*h/sq(1-a)+l.call(prod(p.E,y))-base,l.call(prod(p.F,y)),l.call(prod(p.T,y))};
    b.r=prod(p.R,y);b.s=prod(p.S,y);
    V b0{},m0{},m2{};b0[H]=1;m2[3]=1;
    for(int j=4;j<G;j++)m0[j]=I(-1,1);
    for(int t=0;t<2;t++){
     auto&A=t?p.S:p.R;
     auto&r=t?b.s:b.r;auto &d=b.line[t];
     d[LL]=t?I(0):inv(1-a);
     d[UU]=u.call(r);
     d[RM]=Tr*d[LL]+cr*d[UU];
     d[EM]=Te*d[LL]+ce*d[UU]+l.call(prod(A,w));
     d[BH]=r[H];
     d[AH]=l.call(prod(A,b0));d[AM]=l.call(prod(A,m2));d[AX]=l.call(prod(A,m0));
    }
    spans[i].push_back(b);
    Cell c{};c.e=b.raw.e;c.g=b.raw.g;c.h=b.raw.h;
    o.pieces.push_back({q,a,c,end});
   }
  }
 }
 bool prove(double margin){
  if(!g.theta(margin))return false;
  std::vector<Costs> rates(g.count);
  Costs sum{};
  for(int i=0;i<g.count;i++){
   auto&o=g.s[i];
   if(o.q.h>=g.Q.l)loss.h=max(loss.h,(-g.bd.amax*g.ts[i]).h);
   int l=0;
   for(auto&b:spans[i]){
    Square m=g.matrix(i,o.pieces[l++]);
    if(!m.ok()){
     if(verbose){b.q.print("failed q");b.a.print("a");b.raw.e.print("raw e");b.raw.g.print("raw g");b.raw.h.print("raw h");puts("");m.e.print("e");m.g.print("g");m.h.print("h");puts("");}
     return false;
    }
    mindet=min(mindet,(1-sq(m.g)/(I(m.e.l)*m.h.l)).l);
    auto z=b.evaluate(m);
    for(int j=0;j<TOTAL;j++){
     double v=(b.a*z[j]).h;
     for(int k=i;k<=b.end;k++)rates[k][j].h=max(rates[k][j].h,v);
    }
   }
   for(int j=0;j<TOTAL;j++)sum[j]=sum[j]+g.width(i)*rates[i][j].h;
  }
  for(auto&v:sum)v=root(v);
  if(verbose){
   for(int j=0;j<TOTAL;j++)printf("n%d %.5g ",j,sum[j].h);puts("");
  }
  I su=0,sv=0,hh=0,mm=0,sh=0,sm=0,sx=0;
  for(int i=g.count-1;i>=0;i--){
   I d=g.width(i),q=g.s[i].q,al=g.bd.amax;
   su=su+d*rates[i][BH];sv=sv+d*rates[i][BM];
   I m=al/sq(q),n=2*(q+al),k=4*sq(al)*(1+g.bd.bet)/q;
   I p=root(su)+hh,z=root(sv)+mm;
   I den=1-d*k-sq(d)*m*n;need(den.l>0,"integral coefficient");
   I v=(z+d*n*p)/den, l=p+d*m*v;
   hh=hh+d*m*v;mm=mm+d*(n*l+k*v);
   sh=sh+d*sq(l)*rates[i][AH];sm=sm+d*sq(v)*rates[i][AM];sx=sx+d*sq(v)*rates[i][AX];
  }
  if(verbose)printf("local %.5g %.5g %.5g u0 %.6g %.6g\n",root(sh).h,root(sm).h,root(sx).h,(root(su)+hh).h,(root(sv)+mm).h);
  I xx=1-2*(g.C*sum[LL]*sum[UU]+root(sh)+root(sm)+root(sx));
  I a=rr,b=I(re.mag()),c=ee-loss,f=sum[RM],k=sum[EM];
  if(verbose){loss.print("loss");xx.print("X");puts("");}
  if(a.l<=0)return false;
  I d=c-sq(b)/a,s=xx-sq(f)/a,j=k+b*f/a;
  if(verbose){d.print("ee");s.print("xx");j.print("ex");puts("");}
  if(d.l<=0)return false;
  score=(s-sq(j)/d).l;
  return score>0;
 }
};
}
