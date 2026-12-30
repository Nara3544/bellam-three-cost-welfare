#pragma once
#include "uniform.hpp"
enum Index{ L2,NR2,ND2,NI2,NJ2,CER2,CEE2,FR,FD,MAX};
using Costs=std::array<I,MAX>;
inline Costs cost(const Piece&p,Square m,const Box&b,I P){
 auto &c=p.c; I a=p.a,q=p.q;
 Costs z{};
 z[L2]=m.dual(inv(1-a),0);
 z[NR2]=m.dual(c.ri,-c.ru);
 z[ND2]=m.dual(c.di,-c.du);
 z[NI2]=m.dual(c.ir,-c.ur);
 z[NJ2]=m.dual(c.id,-c.ud);
 z[CER2]=m.dual(b.Tr/(1-a)+b.dr*P*c.ir,-b.dr*P*c.ur);
 z[CEE2]=m.dual(b.Te/(1-a)+b.de*P*c.ir,-b.de*P*c.ur);
 z[FR]=2*(q+a)/cube(q);
 z[FD]=z[FR]*a*(q+a*.5);
 return z;
}
struct Proof{
 const Box& z;
 Costs sums{};
 I Mloss{};
 int verbose;
 double determinant=1,score=0,loc=1;
 Proof(const Box&b,int verb):z(b),verbose(verb){}
 bool finish(){
  I L=root(sums[L2]),NR=root(sums[NR2]),ND=root(sums[ND2]),NI=root(sums[NI2]),NJ=root(sums[NJ2]);
  I CR=root(sums[CER2]),CE=root(sums[CEE2]);
  I VR=sums[FR],VD=sums[FD];
  I B=(z.Q+z.r)*z.A*.5, S=z.C*L+NR;
  I diag=1-VD-B*VR;
  if(verbose>=2){
   L.print("L");NR.print("NR");ND.print("ND");NI.print("NI");NJ.print("NJ");CR.print("CR");CE.print("CE");VR.print("VR");VD.print("VD");puts("");
  }
  if(diag.l<=0)return false;
  I dw=(ND+VR*S)/diag,d0=VR/diag;
  I rw=S+B*dw,r0=B*d0;
  I zw=(rw/z.Q+.5*dw)/(1+z.Q),z0=(r0/z.Q+.5*d0)/(1+z.Q);
  I ww=1-2*(NI*rw+NJ*dw);
  I kr=NI*r0+NJ*d0;
  I cw=CR+kr*z.dr.mag(),ev=CE+kr*z.de.mag()+zw;
  I rr=z.rr,re=absre()+z0*z.dr.mag(),ee=z.ee-2*z0*z.de.mag()-Mloss;
  if(verbose>=2){
   rw.print("rw");r0.print("r0");dw.print("dw");d0.print("d0");zw.print("zw");z0.print("z0");puts("");
   rr.print("rr");re.print("re");ee.print("ee");cw.print("rw");ev.print("ew");ww.print("ww");puts("");
  }
  if(rr.l<=0)return false;
  I ee1=ee-sq(re)/rr,ww1=ww-sq(cw)/rr,ev1=ev+re*cw/rr;
  if(ee1.l<=0 || ww1.l<=0)return false;
  score=(ww1-sq(ev1)/ee1).l;
  return score>0;
 }
 I absre()const{return z.re.mag();}
 bool run(Grid&g,double margin){
  if(!g.theta(margin))return false;
  std::vector<Costs> rates(g.count);
  for(int i=0;i<g.count;i++){
   auto&o=g.s[i];
   I P=expI(-pospart(o.q-g.r)-g.x);P.high(1);
   if(o.q.h>=g.Q.l)Mloss.h=max(Mloss.h,(-g.bd.amax*g.ts[i]).h);
   for(auto&p:o.pieces){
    auto m=g.matrix(i,p);if(!m.ok()){if(verbose)printf("indefinite at q %.5g\n",p.q.l);return false;}
    double det=(1-sq(m.g)/(I(m.e.l)*m.h.l)).l;
    if(det<determinant){determinant=det;loc=o.q.l;}
    auto z0=cost(p,m,g,P);
    for(int j=0;j<MAX;j++){
     double v=(p.a*z0[j]).h;
     for(int l=i;l<=p.end;l++)rates[l][j].h=max(rates[l][j].h,v);
    }
   }
   for(int j=0;j<MAX;j++)sums[j]=sums[j]+g.width(i)*rates[i][j].h;
  }
  return finish();
 }
};
