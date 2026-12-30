#pragma once
#include "flow.hpp"
namespace cert {
struct HullLocal {
 I q,a,z,P,R,H,M,V;
 Local l;
 HCell cell;
};
struct Tube{
 int m;
 I r,Q,k,C,d,h;
 std::vector<HullLocal> t;
 Tube(int n):m(n),t(n){}
};
using Row=std::vector<I>;
inline Row operator+(Row a,const Row &b){for(int i=0;i<int(a.size());i++)a[i]+=b[i];return a;}
inline Row operator-(Row a,const Row &b){for(int i=0;i<int(a.size());i++)a[i]-=b[i];return a;}
inline Row operator*(I b, Row a){for(auto &x:a)x*=b;return a;}
inline Row operator/(Row a,I b){return inv(b)*a;}
inline Row basis(int n,int i){Row b(n);b[i]=1;return b;}
using Mat=std::vector<Row>;
struct Dense {
 int m,n;
 Mat A;
 Dense(int m):m(m),n(m+2),A(n,Row(n)){}
 void add(I c,const Row &a,const Row &b){
   for(int i=0;i<n;i++)if(a[i].mag()>0){
     I t=c*a[i];
     for(int j=0;j<n;j++)if(b[j].mag()>0)A[i][j]+=t*b[j];
   }
 }
 void compute(const Tube &s){
   I C=s.C,r=s.r,Q=s.Q,S=1+Q,d=s.d,k=s.k,h=s.h,M0=k-d/r,M=S-r*h;
   Row rho=basis(n,0),Y=basis(n,1);
   Row Z(n);
   I Rm;
   std::vector<I> star(m+1);
   star[m]=inv(Q);
   for(int i=m-1;i>=0;i--){
     auto &u=s.t[i];I a=u.a;
     Z[i+2]=a/(1-a);
     star[i]=star[i+1]+a*(inv(u.z)-star[i+1]);
     star[i]=cut(star[i],(1-a)*star[i+1]+a/u.z);
     if(i==m-1)Rm=(1-a)*(u.R-a*(u.q+.5*a)*u.P)+k*a*u.z;
   }
   Row V=Y-r/(1+r)*rho+Z,D=C*V-Y;
   D[1]=C-1;
   Row R=D-r*M0*rho, P(n);
   add(C*h,V,V);
   add(-C*h/sq(1+r)+M*d/sq(r)-((1+r)*h-S)*M0,rho,rho);
   add(-2*M/r,rho,D);
   add(-Rm/sq(Q),Y,Y);
   Row T=M0*rho+star[0]*R;
   Row eta=rho;
   for(int i=0;i<m;i++){
     auto &u=s.t[i];auto &l=u.l;I a=u.a,q=u.q,z=u.z;
     Row w=basis(n,i+2);
     Row v=(a/q)*eta;
     add(l.E,w,w);add(2*l.G,w,v);add(l.H,v,v);
     Row Kr=l.Kr*R,Lr=l.Lr*R;
     HCell w0=u.cell;w0.k=w0.R=0; Poly::support=w0.T;
     for(int j=0;j<n;j++){
       w0.P=P[j]; auto b=w0.kl();Kr[j]+=b.K;Lr[j]+=q*b.L;
     }
     add(2*a,w,Kr);add(2*a,v,Lr);
     I Dw=(1-z*star[i+1])*l.dk+star[i+1]*(k-(u.R-a*(q+.5*a)*u.P)/z);
     I Dv=(1-z*star[i+1])*l.dl+star[i+1]*q*(u.R/(q*z)-a*u.P/(2*z));
     T=T+a*(Dw*w+Dv*v+pos(1-star[i]*(q+.5*a))*P);
     I tt=w0.T,b=a*(1-tt),x=cut(q+b,z-a*tt),al=a/z;
     Row pr=R-b*(q+.5*b)*P;
     Row Pn=sq(1-a)*P+2*sq(al)/power(1-al*tt,3)*pr+power(a,3)*tt/x*P+a*(l.pk*w+l.pl*v);
     R=(1-a)*(R-a*(q+.5*a)*P)+a*(l.rk*w+l.rl*v);
     P=Pn;eta=eta+w;
   }
   add(2.,Y,T);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++)A[i][j]=A[j][i]=.5*(A[i][j]+A[j][i]);
 }
};
}
