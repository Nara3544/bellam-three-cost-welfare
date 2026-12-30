#pragma once
#include "calcterm.hpp"
namespace cert {
inline I lambda_avg(I x){
 auto f=[](double a){
   if(a<1e-3)return I(.665,up(2./3));
   I y=I(a);
   return ((1+y)*.5-1+phi(y))/(y*(1-phi(y)));
 };
 return I(f(x.h).l,f(x.l).h);
}
struct TaylorFlux {
 Flow &b;
 int m;
 AF r,Q,K,F0,C,X,d,S,A,H,U,Delta,Ch;
 std::vector<AF> a,q,gh,hc,h,M,V,E,R,f,CW;
 Inverter eq;

 explicit TaylorFlux(Flow&v):b(v),m(v.m),a(m),q(m+1),gh(m+1),hc(m+1),h(m+1),M(m+1),V(m+1),E(m+1),R(m+1),f(m+1),CW(m+1){}
 void start(){
    AF::setup(4+m);
    r=AF::var(b.r,0);Q=AF::var(b.Q,1);K=AF::var(b.k,2);F0=AF::var(b.f[0],3);A=Q-r;S=1+Q;
    AF s=0;
    for(int i=0;i<m;i++){a[i]=AF::var(b.a[i],i+4);s=s+a[i];X=X+xa(a[i]);}
    X.clip(b.X);C=((1+r)*ax(A+X)).clip(b.C);d=(C-S).clip(b.d);
    eq.f.push_back(s-A);q[0]=r;q[m]=Q;
    AF pre=0;
    for(int i=1;i<m;i++){
       pre=pre+a[i-1];
       double w=pre.c.mid()/s.c.mid();
       q[i]=(r+pre+w*(A-s)).clip(b.q[i]);
    }
    for(int i=0;i<m;i++){
       if(q[i].c.l<=0||q[i].c.h>=Q.c.l)throw std::runtime_error("center");
       hc[i]=analyticH(q[i],Q,b.Hc(b.q[i]));
       gh[i]=(S-q[i]*hc[i]).clip(1+b.Mc(b.q[i]));
    }
    hc[m]=1;gh[m]=1;
    H=hc[0];
 }
 AF mom(const AF&v,const AF&mm,I am,I ww){
    I u=ww;
    I m3=u*v.range();
    if(mm.range().l>0)m3.l=max(m3.l,(sq(v.range())/mm.range()).l);
    return v+AF::slack(am*m3/(1-am*u));
 }
 AF vstep(const AF &a,const AF &al,const AF &m,const AF &v,const AF &h,I u){
    I mm=m.range(),vv=v.range();
    I w=1-al.range()*u;
    I K=pos(mm-2*vv+u*vv)/w;
    if(mm.l>0)K.l=max(K.l,(sq(pos(mm-vv))/mm).l);
    return sq(a)*h+2*a*(1-a)*m+sq(1-a)*v+sq(a)*al*AF::slack(K);
 }
 void left(){
   h[m]=1;M[m]=V[m]=E[m]=0;
   AF c0=(1+r)*ax(A);
   AF T=S+(c0-S)*H-K*(S*alg(Q/r)+1-Q+(r-1)*H);
   T=T+(C-c0)*H;
   AF BB=d+K*(1-r),cum=0,st=0;
   CW[0]=R[0]=d;
   for(int i=0;i<m;i++){
     AF x=q[i],z=q[i+1],p=a[i];
     AF pre=BB*ax(r-x),inc=sq(p)*(K-pre*expdef(p));
     cum=(1-p)*cum+inc;
     AF base=K*(z-1)+BB*ax(r-z);
     CW[i+1]=base+cum;
     st=(1-p)*st+inc-(1-p)*p*(x+.5*p)*AF::slack(b.P[i]);
     st.clip(b.ER[i+1]);
     R[i+1]=(base+st).clip(b.R[i+1]);
   }
   AF delta=CW[m]/S;
   AF dh=1/S,m0=0,h0=1,v0=0;
   for(int i=m-1;i>=0;i--){
     const AF &x=q[i],&z=q[i+1],&p=a[i],&mm=M[i+1],&vv=V[i+1];
     I u=b.maxsup(b.q[i+1]);
     if(i==m-1)u=0;
     AF xi=p/x,al=p/z;
     al.clip(b.a[i]/b.q[i+1]);xi.clip(b.a[i]/b.q[i]);
     AF ph=phij(xi);
     I Gi=b.Mc(I(b.q[i].l,b.q[i+1].h))+1;
     I g2=pos(Gi*(1+inv(I(b.q[i].l,b.q[i+1].h)))-b.Hc(I(b.q[i].l,b.q[i+1].h)));
     I lam=lambda_avg(pos(xi.range()));
     AF gg=gh[i]+lam*(gh[i+1]-gh[i])-sq(p)*I(0,g2.h)/8;
     gg.clip(Gi);
     AF ep=1-S*ph+x*(1-ph)*gg;
     AF v1=mom(vv,mm,al.range(),u);
     AF extra=xi*al*ep+sq(al)*v1;
     E[i]=((1-p)*E[i+1]+extra).clip(b.E[i]);
     h[i]=(hc[i]+E[i]).clip(b.hh[i]);
     M[i]=(gh[i]-1-x*E[i]).clip(b.M[i]);
     V[i]=vstep(p,al,mm,vv,h[i+1]-1,u);V[i].clip(b.V[i]);
     // integrate D = int_0^a s(-g'(x+s)) ds
     AF Dc=sq(p)*(.5*(hc[i+1]-gh[i+1])+p*g2/6);
     T=T+K*Dc+CW[i]*extra;
     AF vo=mom(v0,m0,al.range(),u);
     AF de=sq(al)*(vo-Q/S*v1)-Q/S*xi*al;
     delta=delta+CW[i]*de;
     dh=(1-p)*dh+de;
     v0=vstep(p,al,m0,v0,h0,u);
     h0=dh+Q/S*h[i]; m0=Q/S*(1+M[i])-x*dh;
     I si=b.maxsup(b.q[i]);
     I y=pos(1-expi(b.q[i]-b.Q-I(0,b.X.h)));
     m0.clip(I(y.l,(si*h0.range()).h));
     v0.clip(I(sq(y).l,(sq(y)+si*pos(m0.range()-y)).h));
   }
   Delta=delta/Q;
   Ch=C*h[0];
   eq.f.push_back(T);
 }
 std::pair<AF,AF> flux(int i){
   const AF &x=q[i],&z=q[i+1],&p=a[i],&mm=M[i+1],&vv=V[i+1],&hh=h[i+1],&rr=R[i];
   AF al=p/z;
   I u=b.maxsup(b.q[i+1]);if(i==m-1)u=0;
   I t3=b.V[i+1]*u;
   if(b.M[i+1].l>0)t3.l=max(t3.l,(sq(b.V[i+1])/b.M[i+1]).l);
   I xt=b.q[i],zt=b.q[i+1],at=b.a[i],mt=b.M[i+1],vt=b.V[i+1],ht=b.hh[i+1]-1;
   I beta=pos(cut(at/zt,1-xt/zt));
   al.clip(beta);
   I w=1-beta*u;
   AF c0=2+2*al*(z-1)-3*sq(al)*z;
   I c1=-beta-sq(beta)*(zt-1-2*at);
   I corr=(2*beta*c0.range()+c1-sq(beta)*c0.range()*u)*t3/sq(w);
   AF gamma=1+(1-al)*(z-Q+(z-2*p)*mm+c0*vv+AF::slack(corr));
   I pp=b.P[i],sm=pos(mt-vt);
   I sm1=sm+beta*pos(vt-t3)/w,sm2=sm+beta*pos(vt-t3)*(2-beta*u)/sq(w);
   AF sx=mm-vv+AF::slack(beta*pos(vt-t3)/w);
   AF sxx=mm-vv+AF::slack(beta*pos(vt-t3)*(2-beta*u)/sq(w));
   sx.clip(sm1);sxx.clip(sm2);
   I drop=at*(xt+.5*at)*hull(I(0),pp);
   I kr=drop*(zt*ht+(1-zt)*mt+beta*t3)/sq(w)-drop*2*vt/sq(w);
   if(u.h<=.5&&pp.l>=0)kr=pos(kr);
   I zz=(1-beta)*kr+xt*zt*sm*pp-.5*at*xt*(1+t3)*pp;
   I s3=pos(ht-3*mt+3*vt-t3);
   I ss1=pos(mt-2*vt+t3)+beta*(1-u)*pos(vt-t3)/w;
   I pd=sm*pp+.5*pp*(at*s3+ss1)-.5*(1+t3)*pp;
   I dd=drop*sm2/zt+pd;
   AF v=Ch/(1-p)+K*(hh-1-mm);
   AF L=rr*gamma+AF::slack(zz);
   AF W=-(K*x*sx+rr*sxx)/z+AF::slack(dd);
   AF tx=Flow::alf+Flow::bet*x,tz=Flow::alf+Flow::bet*z;
   // F_R = a Z/(q theta(z)); F_R-F_L = a² [alpha (v+W)-beta (L/q-z W)]/(theta(q) theta(z))
   AF cost=(z*v+L/x)/tz;
   AF drift=(Flow::alf*(v+W)-Flow::bet*(L/x-z*W))/(tx*tz);
   AF fr=p*cost;
   AF diff=sq(p)*drift;
   return {fr,diff};
 }
 void finish(){
   AF J0=(K-d/r)*(1+M[0])-Ch*r/(1+r),Jm=K-Delta-(C-1)*h[0];
   f[0]=F0;
   AF F=F0;
   eq.f.push_back(F-J0*r/(Flow::alf+Flow::bet*r));
   for(int i=0;i<m;i++){
     auto [fr,diff]=flux(i);
     eq.diffe.push_back(diff.e);diff.e=0;F=F+diff;f[i+1]=F;
     eq.f.push_back(fr-F);
   }
   eq.f.push_back(F-Jm*Q/(Flow::alf+Flow::bet*Q));
 }
 bool refine(int verbose){
   start();left();finish();
   if(!eq.fit())return true;
   if(verbose>1){
      int j=0;
      for(auto w:{E[0],V[0],h[0],d,Delta,eq.f[1],f[1],f[m]}){
        printf("model%d c %.5g r %.5g:%.5g err %.3g:%.3g\n",j++,w.c.mid(),w.range().l,w.range().h,w.e.l,w.e.h);
      }
      for(int l=0;l<int(eq.f.size());l++){
        AF &w=eq.f[l];printf("f%d c %.5g err %.4g:%.4g\n",l,w.c.mid(),w.e.l,w.e.h);
      }
   }
   Inverter inner=eq;
   for(int j=0;j<3;j++){
      AF e;
      e.b.resize(m+4);e.b[j]=1;
      e.e=-AF::domain[j];
      inner.f[j<2?j+1:m+3]=e;
   }
   inner.end_drift=false; bool fit=inner.fit();
   for(int i=0;i<4+m;i++){
      I &y=i==0?b.r:i==1?b.Q:i==2?b.k:i==3?b.f[0]:b.a[i-4];
      I z=I(y.mid())+eq.bound(i);if(fit&&i>=3)z=cut(z,I(y.mid())+inner.bound(i));
      if(verbose>1)printf("var%d %.7f:%.7f -> %.7f:%.7f\n",i,y.l,y.h,z.l,z.h);
      if(!narrow(y,z))return false;
   }
   if(!narrow(b.q[0],b.r)||!narrow(b.q[m],b.Q)||!narrow(b.A,b.Q-b.r))return false;
   return true;
 }
};
}
