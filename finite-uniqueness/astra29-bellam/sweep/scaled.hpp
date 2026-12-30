#pragma once
#include "end.hpp"
namespace sweep {
using endbox::Point;

using endbox::M;
using endbox::expI;
using endbox::logI;
using endbox::hc;
inline I join(I l,I h){return {l.l,h.h};}
}
#include "slopes.hpp"
namespace sweep {
template<class T>
std::array<T,3> zero(const std::array<T,M>&v,bool prefix=false){
 auto [r,A,K,p,u0,v0,x0,h0,g0,b0,J2,J3]=v;
 T u=p*u0,vv=p*v0,x=p*x0,Q=r+A,q=r+u,B=Q-vv,P=expI(A+x);
 T C=(1+r)*P,d=C-1-Q;
 T hc1=1+hc(r,Q),h=hc1+p*h0;
 T G=(r-1)*(hc1-1)+(1+Q)*logI(1+A/r)-A-p*g0;
 T H=(B*(1+hc(r,B))+expI(vv-A))/(1+B);
 T E=(r-1)*(H-1)+B*logI(B/r)-A+vv;
 T t=u/q,w2=t*t*J2,w3=2*t*J2+t*t*J3;
 T e=(Q-q*(h-u/r-w2))/(1-u);
 T last=prefix?h*(C/(1-vv)-1)+(K*vv+(K*(B-1)+(d+K*(1-r))*expI(vv-A))/B+p*b0)/(1+Q)-K
              :1+h*(C/(1-vv)-1)-K+(d*H-K*E+p*b0)/B;
 return {h*P*q/(1-u)+d*q/(r*r)+d/q*(e+w3)-K*(1+e),
         last,
         1+Q+h*d-K*G};
}
inline bool contract(Point& z,bool prefix=false){
 if((z[1]-z[5]*z[3]).l<=0)return true;
 Point center,shift;
 std::array<Slope,M> box{};
 for(int i=0;i<M;i++){
  center[i]=z[i].mid();shift[i]=z[i]-center[i];
  box[i]=Slope(z[i],center[i]);box[i].g[i]=1;
 }

 auto D=zero(box,prefix);
 double m[3][6]{};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){m[i][j]=D[i].g[j].mid();m[i][j+3]=(i==j);}
 for(int i=0;i<3;i++){
  double d=m[i][i];if(std::abs(d)<1e-8)return true;
  for(double &x:m[i])x/=d;
  for(int j=0;j<3;j++)if(i!=j){
   double f=m[j][i];for(int k=0;k<6;k++)m[j][k]-=f*m[i][k];
  }
 }
 for(int i=0;i<3;i++){
  I f=0;Point a{};
  for(int j=0;j<3;j++){
   f=f+m[i][j+3]*D[j].m;
   for(int k=0;k<M;k++)a[k]=a[k]+m[i][j+3]*D[j].g[k];
  }
  Point tail{};I h=0;
  for(int j=M-1;j>=0;j--){tail[j]=h;h=h+a[j]*shift[j];}
  if(!(h+f).has(0))return false;
  for(int j=0;j<M;j++){
   I sum=f+tail[j];
   if(a[j].l>0){if(!shift[j].cut(-sum/a[j]))return false;}
   if(a[j].h<0){if(!shift[j].cut(sum/(-a[j])))return false;}
   f=f+a[j]*shift[j];
  }
 }
 for(int i=0;i<M;i++)if(!z[i].cut(center[i]+shift[i]))return false;
 return true;
}
struct Window{
 I r,A,K,p,U,V,X,H,G,B,J2,J3;
 Window(I R,I a,I odds,I prob):r(R),A(a),K(odds),p(prob),U(0,1),V(0,5),
 X(0,5),H(0,1e6),G(0,1e6),B(-1e6,1e6),J2(0,5),J3(0,10){}
 Point get()const{return {r,A,K,p,U,V,X,H,G,B,J2,J3};}
 void put(const Point &v){r=v[0];A=v[1];K=v[2];p=v[3];U=v[4];V=v[5];X=v[6];H=v[7];G=v[8];B=v[9];J2=v[10];J3=v[11];}
 bool order(){return A.low(U.l)&&A.high(V.h)&&U.high(A.h)&&V.low(A.l);}
 bool possible(int n){
   if(!order())return false;
   if((A-p*V).l<=0)return true;
   auto a=get();
   for(int i=0;i<n;i++)if(!contract(a))return false;
   put(a);
   return order();
 }
 bool basic(){
   if(!order())return false;
   I Q=r+A,L=logI(1+A/r),l=p*L;
   if(!U.low((r*L*(1+l*(.5+l/6))).l)||!U.high(A.h)||!V.low(A.l)||
      !V.high((Q*L*(1-l*.5+sq(l)/6)).h))return false;
   if(p.l>0&&!V.high((I(.32)/p.l).h))return false;
   I u=p*U,v=p*V;
   if((Q-v).l<=0)return true;
   if(!U.low((r*V/(Q-v)).l)||!V.high(((Q-v)*U/r).h))return false;
   I smax(0,((Q+r)*L*.5).h);
   smax.high(V.h);
   if(!smax.high((A+(A-U)*(V-A)/A).h))return false;
   if(!X.low((sq(A)*(.5+p*A/3+sq(p*A)/4)).l)||!X.high((smax*A*(.5+v/(3*(1-v)))).h))return false;
   I T=A+p*X,low=(1+I(r.l))*(::expI(I(T.l))-1)-A.l;
   if(low.l>(K*r).h)return false;
   Domain d{r,A,p*X,K,Q,0,0,0,0};
   if(!d.basic()||!K.cut(d.K))return false;
   if(p.l>0&&!X.high((d.x/p.l).h))return false;
   I Ec(0,(A-u).h),ee=hc(r+u,Q);
   if(Q.h<=1){
     if(!Ec.high(pospart(A-u-(r+u)*ee).h))return false;
   }
   I tau=pospart(1-expI(-A-p*X+u)),t=U/(r+p*U)*p;
   if(tau.h<1&&(t*tau).h<1){
     I k=tau/(1-t*tau);
     if(!J2.high((k*Ec).h)||!J3.high((k*J2).h))return false;
   }
   return true;
 }
};
struct Coeff{
 I h,g,c;
};
inline I pos(I x){return pospart(x);}
// Continuous terminal weight, including the unit terminal atom.
inline I HH(I q,I b,bool root){
 I h=1+hc(q,b);
 if(root)return h;
 return (b*h+expI(q-b))/(1+b);
}
}
