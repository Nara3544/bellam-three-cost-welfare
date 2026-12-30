#pragma once
#include "station_base.hpp"
#include "width.hpp"
#include "energy.hpp"
inline bool endpoint(Chamber& b){
 I &r=b.r,&A=b.A,&K=b.K,&u=b.u,&v=b.v,&x=b.x;
 I Q=r+A;
 if(Q.h>1||Q.l<=v.h||(v*(1+b.bet)).h>2)return true;
 I beta=b.bet,kbar=b.kbar,tau=pospart(1-expI(-A-x));
 I H=hc(r,Q),E=pospart(A-r*H),Z=pospart(H-E);
 I F=(1-Q)*.5+(1+Q)*beta/6+tau*E;
 I s2=A*kbar;
 I ec=I(0,(F*kbar*A/(r*Q)+(1+beta)*(1+Q)*.5*kbar*logI(1+A/r)).h);
 I gc=I(0,((1+beta)*.5*(F+(1+Q)*Q*.5)*s2+kbar*(E+v*Z)*.5).h);
 I q=Q-v,D=b.Dmax;
 I rb=I(-(D*(q+r)*pospart(A-v)*.5).h,(K*s2).h);
 I el=rb/q-D*.5;
 I t=u/(r+u);if(!t.high((beta/(1+beta)).h))return false;
 I w=1-t*tau;
 if(w.l<=0)return true;
 I w2=I(0,(sq(t)*tau*E/w).h);
 I w3=I(0,((inv(sq(w))-1)*E).h);
 endbox::Point vals{r,A,K,u,v,x,ec,gc,0,-el,w2,w3};
 if(!endbox::contract(vals))return false;
 r=vals[0];A=vals[1];K=vals[2];u=vals[3];v=vals[4];x=vals[5];
 return true;
}
inline void tighten(Cover& c,int n,int parts){
 auto z=c.out;
 auto cut=[](I a,int i,int k){return cap(a,a.l+(I(a.h)-a.l)*I(i,i+1)/k);};
 long kept=0,touched=0;
 auto agg=[&](I&a,I b){a=kept?hull(a,b):b;};
 auto lines=c.lines;
 for(int i=0;i<parts;i++)for(int j=0;j<parts;j++){
  auto b=z;b.r=cut(z.r,i,parts);b.A=cut(z.A,j,parts);
  auto linecheck=[&](){
   for(int l=0;l<4;l++){
    double fac=Cover::M[l];I y=lines[l];
    if(!b.A.cut(y+fac*b.r)||!b.r.cut((b.A-y)/fac))return false;
   }
   return true;
  };
  if(!linecheck())continue;
  ++touched;
  bool ok=true;
  for(int t=0;t<5;t++)if(!b.band(n,false,true)||!endpoint(b)){ok=false;break;}
  if(!ok)continue;
  agg(c.out.r,b.r);agg(c.out.A,b.A);agg(c.out.K,b.K);
  for(int l=0;l<4;l++)agg(c.lines[l],b.A-Cover::M[l]*b.r);
  kept++;
 }
 need(kept>0,"empty stationary");
 printf("shrunk m>=%d parts=%d touched=%ld kept=%ld ",n,parts,touched,kept);
 c.out.r.print("r");c.out.A.print("A");c.out.K.print("K");puts("");fflush(stdout);
}
