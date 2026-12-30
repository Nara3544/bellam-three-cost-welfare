#pragma once
#include "precise.hpp"
#include "jetflow.hpp"
#include "contract.hpp"
#include "collective.hpp"
#include "contrast.hpp"
namespace cert {
inline I ratio1(I w){
 // log(1+w)/w via atanh(w/(2+w)) with positive tail bound
 I t=pos(w)/(2+pos(w));
 if(t.h>.35){
    auto g=[](double x){return x<1e-6?I(down(1-x),1.0):logi(1+I(x))/x;};
    return I(g(w.h).l,g(w.l).h);
 }
 I y=1+pos(w)*.5;
 I b=inv(13)+I(0,(sq(t)/(15*(1-sq(t)))).h);
 for(int j=11;j>=1;j-=2)b=inv(j)+sq(t)*b;
 return b/y;
}
inline I phi(I w){
 // ((1+w)ln(1+w)-w)/w² = int_0^1 (1-s)/(1+ws)
 auto l=[](double x){
   if(x<=.01)return .5-I(x)/6+sq(I(x))/12-power(I(x),3)/20+I(0,(power(I(x),4)/30).h);
   return ((1+I(x))*logi(1+I(x))-x)/sq(I(x));
 };
 return I(l(w.h).l,l(w.l).h);
}
struct FPair{I cost,ratio, Z,D;};
struct Estimates{
 I q,a,z,U;
 I h,V,M,eh,ev,r0,er,P,P1;
 I R;
};
// B_R = C*h/(1-a) + mu K; D=B_R+q mu L
// Z=qz B_R, W=qz D; no division by a
struct FluxK{I Z,D,delta;};
inline FluxK zw(const Estimates &e,I Q,I Ch,I k){
 auto [q,a,z,u,h,V,M,eh,ev,r0,er,P,P1,R]=e;
 I alpha=pos(cut(a/z,1-q/z)),beta=1-alpha;
 I w=1-alpha*u;
 I mh=pos(h-1);
 I t3=V*u;
 if(M.l>0)t3.l=max(t3.l,(sq(V)/M).l);
 I sm=pos(M-V);
 I sm1=sm+alpha*pos(V-t3)/w;
 I sm2=sm+alpha*pos(V-t3)*(2-alpha*u)/sq(w);
 I g2=(2+2*alpha*(z-1)-3*sq(alpha)*z+(-alpha-sq(alpha)*(z-1-2*a))*u)/sq(w);
 I gx=1+beta*(z-Q+(z-2*a)*M+g2*V);
 I H=pos(cut(mh-M,(Q-z-(1+z)*M)/z));
 I f=Ch/(1-a)+k*H;
 I pdrop=a*(q+.5*a)*hull(I(0),P);
 // P component in K via -drop*f_R + st*meanP - (a/2z)t^3 P_+.
 I kr=pdrop*(z*mh+(1-z)*M+alpha*t3)/sq(w)-pdrop*2*V/sq(w);
 if(u.h<=.5&&P.l>=0)kr=pos(kr);
 I zz=R*gx+beta*kr+q*z*(sm*P)-.5*a*q*(1+t3)*P;
 I s3=pos(mh-3*M+3*V-t3);
 I ss1=pos(M-2*V+t3)+alpha*(1-u)*pos(V-t3)/w;
 I pd=sm*P+.5*P*(a*s3+ss1)-.5*(1+t3)*P;
 I ww=q*(-k*q*sm1-(R-pdrop)*sm2)+q*z*pd;
 I diff=R*gx+q*(k*q*sm1+R*sm2)+beta*kr-q*pdrop*sm2+
          .5*sq(q)*P*(1+t3)-.5*q*z*P*(a*s3+ss1);
 return {q*z*f+zz,q*z*f+ww,cut(diff,zz-ww)};
}
struct Flow:Shape {
 static constexpr double alf=.31, bet=2.48;
 I I0;
 std::vector<I> E,V,EU,M,ER,P1,nu,lrt,crt;
 std::vector<I> f,zb,wb;
 Flow(int n):Shape(n),E(n+1),V(n+1),EU(n+1),M(n+1),ER(n+1),P1(n+1),nu(n),lrt(n),crt(n),f(n+1),zb(n),wb(n){}
 static I theta(I x){return alf+bet*x;}
 static I tc(I q,I a){return bet+alf*ratio1(a/q)/q;}
 static I len(I x,I y){return bet*(y-x)+alf*logi(y/x);}
 bool init(const ClockMetric& L){
   I low=L.D.K+(L.D.F+L.metricfactor*sq(L.I0)/m)/L.D.A;
   if(!Shape::init(L,I(max(4.0378,low.l),L.D.K.h)))return false;
   I0=len(r,Q);
   I tau=.80*I(L.D.lam(Q).l);
   if(tau.l>0){
     I s0=0;
     for(int i=1;i<=L.NB;i++)s0+=root(pos(L.D.lam(L.q[i])-tau));
     s0*=A/L.NB;
     B.h=min(B.h,((-L.D.F/L.metricfactor-sq(s0)/m)/tau).h);
     if(B.empty())return false;
   }
   for(int i=0;i<=m;++i){
     E[i]=I(0,inf);EU[i]=pm(inf);V[i]=I(0,1);M[i]=I(0,1);
     ER[i]=P1[i]=R[i]=P[i]=pm(inf);hh[i]=I(1,inf);

     f[i]=pm(inf);
     if(i<m){
       nu[i]=I(0,inf);lrt[i]=crt[i]=pm(inf);
       zb[i]=wb[i]=pm(inf);
     }
   }
   hh[m]=1;hh[0]=h;
   return true;
 }
 I maxsup(I z)const{
   return I(0,min(pos(Q-z).h,(1-expi(z-Q-X)).h));
 }
 I Hc(I x)const{return tab.hc(x,Q);}
 I Mc(I x)const{
    auto f=[&](double x,double y){return x>=y?I(0.):I(y)-I(x)*tab.hc(x,y);};
    return I(f(x.h,Q.l).l,f(x.l,Q.h).h);
 }
 I Uc(I x)const{
   return I(uc(x.h,Q.l).l,uc(x.l,Q.h).h);
 }
 I baseline(I x)const{
   auto b=[](I p,I d,I k,I r){return d*expi(-p)+k*(p+(1-r)*(expi(-p)-1));};
   I p=pos(x-r);
   // monotone in p along the true parameter d<=k*r
   return I(b(p.l,d.l,k.l,r.l).l,b(p.h,d.h,k.h,r.h).h);
 }
 bool mass(bool stationary=true){
   E[m]=0;V[m]=0;M[m]=0;EU[m]=0;
   I G=0,sub=0;
   I upper=0,lower=0;
   I btail=0;
   for(int i=m-1;i>=0;i--){
      I x=q[i],b=a[i],z=q[i+1],al=cut(b/z,1-x/z);
      I u=maxsup(z),mm=M[i+1],hv=V[i+1];
      I w=1-al*u;
      I gc=1+Mc(I(x.l,z.h));
      I p=phi(pos(b/x));
      I cm=1-S*p+I((.5*x*gc).l,(.5*z*gc).h);
      I f=cm+(1-al)*hv/w;
      I e=(1-b)*E[i+1]+(b/x)*al*f;
      I f0=(1-b)*hh[i+1]+S*al+(b/x)*al*(1+(1-al)*hv/w);
      btail+=sq(b);
      btail.h=min(btail.h,(B-sq(pos(x-r))/max(1,i)).h);
      I ls=logi(Q/x);

      upper=I(0,max(upper.h,f.h));
      I lb=i==m-1?f:I(min(f.l,lower.l),max(f.h,lower.h));
      lower=lb;
      I sm=I((sq(ls)/(m-i)).l,(pos(btail)/(x*Q)).h);
      if(!narrow(e,sm*I((expi(x-Q-X)*lb).l,upper.h)))return false;
      if(!narrow(E[i],e)||!narrow(hh[i],Hc(x)+E[i])||!narrow(hh[i],f0))return false;
      if(!narrow(M[i],Mc(x)-x*E[i])||!narrow(M[i],Q-x*hh[i]))return false;
      G+=b*(1+mm);
      sub+=sq(b)*(.5*((1+z)*Hc(z)-S))+b*z*E[i+1];
      I mm2=pos(mm-hv),K=(mm-2*hv+u*hv)/I(x.l,z.h);
      if(mm.l>0)K.l=max(K.l,(sq(mm2)/(mm*z)).l);
      K=pos(K);
      I v=sq(b)*(hh[i+1]-1)+2*b*(1-b)*mm+sq(1-b)*hv+power(b,3)*K;
      I m0=Mc(z),v0=Uc(z);
      I e3=I((-8*gc-2*S/x).l,(4*(Hc(x)-1)).h);
      I ev=sq(1-b)*EU[i+1]+sq(b)*(m0-v0)+power(b,3)*K+b*(b-2*(1-b)*z)*E[i+1]+power(b,3)*e3/6;
      if(!narrow(EU[i],ev)||!narrow(V[i],v)||!narrow(V[i],Uc(x)+ev)||!narrow(V[i],maxsup(x)*M[i]))return false;
      if(hh[i].l>1&&!narrow(V[i],I((sq(M[i])/(hh[i]-1)).l,1)))return false;
      if(!narrow(EU[i],V[i]-Uc(x)))return false;
   }
   if(!stationary)return narrow(h,hh[0]);
   I gg=S*logi(Q/r)+1-Q+(r-1)*Hc(r);
   if(!narrow(G,I(A.l,(gg-sub).h)))return false;
   if(!narrow(h,hh[0])||!narrow(k,(S+d*h)/G)||!narrow(h,(k*G-S)/d))return false;
   hh[0]=h;
   return true;
 }
 bool moments(){
   R[0]=d;ER[0]=0;P[0]=0;P1[0]=0;


   for(int i=0;i<m;i++){
     I x=q[i],b=a[i],z=q[i+1],T=maxsup(z),v=b*(1-T);
     I al=cut(b/z,1-x/z),u=1-al*T;
     I rv=R[i]-(x*v+.5*sq(v))*P[i];
     I pp=sq(1-b)*P[i]+2*sq(al)*rv/power(u,3)+sq(b)*al*T*P[i]/u;
     I p1=power(1-b,3)*P1[i]+6*power(al,3)*rv/power(u,4)+3*sq(b)*al*P[i]/sq(u)-power(b,3)*al*T*P1[i]/u;
     if(!narrow(P[i+1],pp)||!narrow(P1[i+1],p1))return false;
     I term=(1-b)*(x+.5*b)*b*P[i];
     I rp=(1-b)*R[i]+k*b*z-term;
     I bc=(d+k*(1-r))*expi(r-x);
     I varphi=I((.5-b/6).l,(.5-b/6+sq(b)/24).h);
     I er=(1-b)*ER[i]+sq(b)*(k-bc*varphi)-term;

     I bb=baseline(z);
     if(!narrow(ER[i+1],er)||!narrow(R[i+1],rp)||!narrow(R[i+1],bb+er))return false;
   }
   return true;
 }
 Estimates obj(int i,I x,I b,I z)const{
   I u=maxsup(z);
   I hc=Hc(z),mm=pos(cut(M[i+1],Mc(z)-z*E[i+1]));
   I vh=pos(cut(V[i+1],Uc(z)+EU[i+1]));
   I rc=baseline(x);
   return {x,b,z,u,cut(hh[i+1],hc+E[i+1]),vh,mm,E[i+1],EU[i+1],rc,ER[i],P[i],P1[i],cut(R[i],rc+ER[i])};
 }
 // Derivative with respect to q,a, holding deviations fixed
 FPair fine(int i,I x,I b,I z,Estimates e,I Z,I D)const{
    I a0=pos(cut(b/z,1-x/z)),th=1-a0,u=e.U;
    I sm=pos(e.M-e.V);
    I t3=e.V*u;if(e.M.l>0)t3.l=max(t3.l,(sq(e.V)/e.M).l);
    I w=1-a0*u,dv=pos(e.V-t3);
    I g1=(2+2*a0*(z-1)-3*sq(a0)*z+(-a0-sq(a0)*(z-1-2*b))*u)/sq(w);
    I sxx=sm+a0*dv*(2-a0*u)/sq(w);
    I pd=b*(x+.5*b)*hull(I(0),e.P);
    I hh=pos(e.h-1);
    I kr=pd*(z*hh+(1-z)*e.M+a0*t3)/sq(w)-pd*2*e.V/sq(w);
    if(u.h<=.5&&e.P.l>=0)kr=pos(kr);
    I zzp=th*kr+x*z*(sm*e.P)-.5*b*x*(1+t3)*e.P;
    I diffp=th*kr-x*pd*sxx+.5*sq(x)*e.P*(1+t3)-.5*x*z*e.P*(b*pos(hh-3*e.M+3*e.V-t3)+pos(e.M-2*e.V+t3)+a0*(1-u)*dv/w);
    I x0=x.mid(),b0=b.mid(),z0=x0+b0;
    // The center need not obey the clipped z bound: use a center in the polygon.
    I bmid=cut(b,z-x0);
    if(bmid.empty()) return {pm(inf),pm(inf),Z,D};
    b0=bmid.mid();z0=x0+b0;
    if(i==0){x0=x;z0=x0+b0;}
    if(i==m-1){z0=Q;b0=z0-x0;}
    if((i!=0&&x0.l<r.h)||(i!=m-1&&z0.h>Q.l)||b0.l<0)return {pm(inf),pm(inf),Z,D};
    I q0=hull(x,x0),a1=hull(b,b0),y0=hull(z,z0);
    auto evaluate=[&](I q,I a,I y,bool){
       using T=PairJet;
       T qq(q,1),aa(a,0,1),yy(y,1,1),al=aa/yy;
       I base=baseline(q);
       I hc=Hc(y),mc=Mc(y),uc0=Uc(y);
       T h2(hc+e.eh,-(1+mc)/y,-(1+mc)/y);
       T mm(mc-y*e.eh,1+mc-hc-e.eh,1+mc-hc-e.eh);
       T vv(uc0+e.ev,2*(uc0-mc),2*(uc0-mc));
       T rr(base+e.er,k*q-base,0);

       // Keep g1 and the pointwise P terms as independent errors.
       T zcore=rr*(1+(1-al)*(yy-Q+(yy-2*aa)*mm+g1*vv));
       T Z0=qq*yy*(C*h/(1-aa)+k*(h2-1-mm))+zcore+zzp;
       T diff=zcore+qq*(k*qq*(mm-vv+a0*dv/w)+rr*(mm-vv+a0*dv*(2-a0*u)/sq(w)))+diffp;
       T d=T(1)-diff/Z0;
       I xi=a/q;
       I l=ratio1(xi);
       // |(log(1+xi)/xi)'|=phi(xi)/(1+xi)
       I lp=-phi(xi)/(1+xi);
       T rat(l,-lp*xi/q,lp/q);
       T cost=Z0/((alf+bet*yy)*(bet*qq+alf*rat));
       T factor=((bet*diff/Z0-alf*d/yy)/(alf+bet*qq));
       return std::pair<T,T>(cost,factor);
    };
    auto [co,fa]=evaluate(q0,a1,y0,false);
    auto [cc,fc]=evaluate(x0,b0,z0,true);
    I rc=cc.y+co.x*(x-x0)+co.b*(b-b0);
    I rf=fc.y+fa.x*(x-x0)+fa.b*(b-b0);
    return {rc,1+b*rf,Z,D};
 }
 bool flux(int i,int nq,int na){
   I zz(inf,-inf),ww=zz,cost=zz,ratio=zz;
   auto piece=[](I a,int j,int n){
     return I(j?a.l+(a.h-a.l)*j/n:a.l,j==n-1?a.h:a.l+(a.h-a.l)*(j+1)/n);
   };
   for(int s=0;s<nq;s++)for(int t=0;t<na;t++){
      I x=piece(q[i],s,nq),b=piece(a[i],t,na),z=cut(q[i+1],x+b);
      if(z.empty()||!narrow(x,z-b)||!narrow(b,z-x))continue;
      if(cut(nu[i],b*tc(x,b)).empty())continue;
      auto e=obj(i,x,b,z);
      if(e.h.empty()||e.M.empty()||e.V.empty()||e.R.empty())continue;
      auto [Z,D,delta]=zw(e,Q,C*h,k);
      Z=cut(Z,zb[i]);D=cut(D,wb[i]);if(Z.empty()||D.empty())continue;
      I rat=pm(inf);
      if(Z.l>0)rat=cut((1-b/z*D/Z)*theta(z)/theta(x),1+b*(bet*delta-alf*D/z)/(theta(x)*Z));
      zz=hull(zz,Z);ww=hull(ww,D);
      I c=Z/(theta(z)*(bet*x+alf*ratio1(b/x)));
      if(Z.l>0){
        FPair a=fine(i,x,b,z,e,Z,D);
        c=cut(c,a.cost);rat=cut(rat,a.ratio);
      }
      cost=hull(cost,c);ratio=hull(ratio,rat);
   }
   if(!narrow(zb[i],zz)||!narrow(wb[i],ww)||!narrow(crt[i],ratio)||!narrow(lrt[i],cost))return false;
   return true;
 }
 bool ends(){
    I Int=0;
    for(int i=0;i<m;i++){
      I b=a[i],x=q[i],z=q[i+1];
      Int=Int+sq(b)*R[i]/(x*z)-b*(1-b*.5+.5*sq(b)/z)*P[i];
    }
    I delta=(R[m]/Q-Int)/S;
    Contrast ctrl;
    if(!ctrl.get(*this)||!narrow(delta,ctrl.diff))return false;
    I M0=k-d/r;
    I g=1+M[0];
    I jj=f[0]*theta(r)/r;
    I jm=f[m]*theta(Q)/Q;
    if(!narrow(jj,M0*g-C*h*r/(1+r)))return false;
    if(!narrow(jm,k-delta-(C-1)*h))return false;
    if(!narrow(h,(k-delta-jm)/(C-1))||!narrow(k,jm+delta+(C-1)*h))return false;
    if(!narrow(d,(k-delta-jm)/h-Q))return false;
    if(!narrow(d,r*(k-(jj+C*h*r/(1+r))/g)))return false;
    if(!narrow(k,d/r+(jj+C*h*r/(1+r))/g))return false;
    if(M0.l>0&&!narrow(h,(M0*S-jj)/(M0*r+C*r/(1+r))))return false;
    if(!narrow(C,S+d)||!narrow(X,logi(C/(1+r))-A))return false;
    if(!narrow(f[0],jj*r/theta(r))||!narrow(f[m],jm*Q/theta(Q)))return false;
    for(int pass=0;pass<2;pass++)
     for(int l=0;l<m;l++){
        int i=pass==0?l:m-1-l;
        if(!narrow(f[i+1],f[i]/crt[i])||!narrow(f[i],f[i+1]*crt[i]))return false;
        if(!narrow(nu[i],f[i+1]/lrt[i])||!narrow(a[i],nu[i]/tc(q[i],a[i])))return false;
     }
    return true;
 }
 bool widen(int n=2){
   for(int i=0;i<m;i++){
     int nq=max(1,int(std::ceil(q[i].width()*n/(q[i].l*.09))));
     int na=max(1,int(std::ceil(a[i].width()*n/(q[i].l*.15))));
     if(!flux(i,nq,na))return false;
     if(lrt[i].l<=0||crt[i].l<=0)throw std::runtime_error("nonpositive flux");
     if(!narrow(nu[i],a[i]*tc(q[i],a[i])))return false;
   }
   std::vector<I> left(m+1),right(m+1);
   for(int i=0;i<m;i++)left[i+1]=left[i]*crt[i]+inv(lrt[i]);
   for(int i=m-1;i>=0;i--)right[i]=(right[i+1]+inv(lrt[i]))/crt[i];
   for(int i=0;i<=m;i++){
     I den=left[i]+right[i];
     if(!narrow(f[i],I0/den))return false;
     if(i>0&&!narrow(nu[i-1],I0/(1+lrt[i-1]*(left[i-1]*crt[i-1]+right[i]))))return false;
     if(i>0&&i<m){
       I s=I((I(left[i].l)/(I(left[i].l)+right[i].h)).l,(I(left[i].h)/(I(left[i].h)+right[i].l)).h);
       I mid=q[i].mid();
       I e=I(s)*I0-len(r,mid);
       I e2=I(1-s)*I0-len(mid,Q);
       I dif=cut(e,-e2);
       if(!narrow(q[i],mid+dif/(bet+I(alf)/q[i])))return false;
     }
   }
   for(int i=0;i<m;i++){
     I x=q[i],b=a[i],z=q[i+1],Z=zb[i];
     if(!narrow(a[i],nu[i]/tc(x,b)))return false;
     if(Z.l>0&&!narrow(a[i],f[i+1]*theta(z)*x/Z))return false;
   }
   return true;
 }
 // One complete application of the necessary conditions. False excludes the box.
 bool pass(int detail){
   return order() && mass() && moments() && widen(detail) && ends();
 }
};
}
