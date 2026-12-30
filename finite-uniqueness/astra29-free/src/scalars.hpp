#pragma once
#include "shape_witness.hpp"
namespace cert {
// Enclosures for e^x and log(x)+EiL(x), all x dyadic grid; linear interpolation with Taylor bound.
struct Transcend {
 static constexpr int SCALE=16384, N=16+SCALE*3/2;
 std::array<I,N> e,ell;
 Transcend(){
    for(int i=0;i<N;++i){
      double x=double(i)/SCALE;
      e[i]=exp1p(x);
      if(i>0)ell[i]=log1p_pos(x)+EiL(x);
    }
 }
 // Taylor at nearest grid point, remainder sign
 I ex(double x)const{
   int i=int(x*SCALE+.5);
   require(i>=0&&i<N,"ex grid");
   I d=I(x)-double(i)/SCALE;
   return e[i]*(1+d*(1+d*(.5+d/6))+I(0,0x1p-63));
 }
 I lx(double x)const{
   int i=int(x*SCALE+.5);
   require(i>0&&i<N,"lx grid");
   double c=double(i)/SCALE;
   I d=I(x)-c,w=I(1)/c;
   // derivative exp(-x)/x. Second derivative -exp(-x)(1+1/x)/x.
   I b=I(1)/I(min(c,x));
   return ell[i]+d*w/e[i]*(1-.5*d*(1+w))+
      d*sq(d)*I(0,(b*(1+2*b+2*sq(b))/6).h);
 }
 I hc(double x,double Q)const{
   I exx=ex(x);return exx*(inv(ex(Q))+(1+I(Q))*(lx(Q)-lx(x)));
 }
 I hc(I x,I Q)const{
   return I(x.h>=Q.l?1:hc(x.h,Q.l).l,hc(x.l,Q.h).h);
 }
};
inline const Transcend tab;
struct Domain {
 I r,Q,K,m; // m is positive or 0 if count-free
 I A,S,C0,d0,H,g,expo,U,F,beta,J;
 Domain(I a,I b,I k,I count):r(a),Q(b),K(k),m(count){
   A=Q-r;S=1+Q;
   expo=expi(A);C0=expo*(1+r);
   d0=I((expi(I(Q.l)-r.h)*(1+I(r.h))-1-Q.l).l,(expi(I(Q.h)-r.l)*(1+I(r.l))-1-Q.h).h);
   C0=S+d0;
   H=tab.hc(r,Q);g=S-r*H;
   U=S*logi(Q/r)+1-Q+(r-1)*H;
   I val=S+d0*H-K*U;
   I Hr=(H+inv(Q*expo))/S;
   I fr=(K-d0/r)*g-r*expo*H;
   I fq=1+(C0-1)*H+d0*Hr-K*(logi(Q/r)+inv(Q)+(r-1)*Hr);
   I ac=r.mid(),bc=Q.mid(),hc=tab.hc(ac,bc),dc=(1+ac)*expi(bc-ac)-1-bc;
   I fmid=1+bc+dc*hc-K*((1+bc)*logi(bc/ac)+1-bc+(ac-1)*hc);
   F=cut(val,fmid+fr*(r-ac)+fq*(Q-bc));
   beta=(1-r+d0/K)*expi(r);
   J=C0*H/K;
 }
 I lam(I x)const{
    I h=tab.hc(x,Q),z=S-x*h;
    I B=K*(x-1+beta/expi(x));
    I l=(1-Q+x*z)/(2*sq(x));
    return .5*(C0*H+K*((1+x)*h-S))+B*l;
 }
};
struct Box{I r,Q;};
inline std::pair<Box,Box> divide(Box a,double rw=1.0){
 Box b=a;
 if(a.r.width()*rw>a.Q.width())a.r.h=b.r.l=a.r.mid();
 else a.Q.h=b.Q.l=a.Q.mid();
 return {a,b};
}
}
