#pragma once
#include "stage.hpp"
#include "values.hpp"
#include "cone.hpp"
namespace fixed {
struct Future {
 Form zero,controls[4];
 void init(Aff z,Aff d,Aff T) {
  Aff poly[3][5]={
#include "coeff.inc"
  };
  Form c[5];Aff scale=rcp(asq(z));
  for(int i=0;i<5;i++)c[i]={poly[0][i]*scale,poly[1][i]*scale,poly[2][i]};
  zero=c[0];Aff l=rcp(1-d*T),t=T;
  controls[0]=c[1];
  controls[1]=l*(c[1]+(t/3)*c[2]);
  controls[2]=asq(l)*(c[1]+(2*t/3)*c[2]+(asq(t)/3)*c[3]);
  controls[3]=(l*asq(l))*(c[1]+t*(c[2]+t*(c[3]+t*c[4])));
 }
};
struct Full: Vectors {
 Aff iz,iq,ib,lo,life,L2,alpha,kk;
 Form init0,init1,Tv,rawA,rawB,pen;
 Future geom;
 Aff P[2],nu[2],add[2],D[2],H[2],ll[2];
 Aff U[2][2],J[2][2],Tmax;
 void prepare(const Stage&G,const Surface&srf){
   const Cell&c=G.a;
   init(c,G.l,G.f);
   iz=rcp(Z);iq=rcp(q);ib=rcp(b);
   lo=L*iz*rcp(Q);
   geom.init(Z,j,T);
   Aff duty=G.duty;
   init0=correction(srf,c,t,w,A,Z,a)-Form{duty,0,duty};
   Aff cost=5.5*j*weight_aff(j,c.del)*(pre+post);
   init1={a*asq(iz)-cost*asq(1+.1875*iz),0,-cost};
   rawA={asq(iz),-iz*iq,0};
   rawB={-j,-j,-1};
   Tv=linear(G.R);
   alpha=G.c;
   pen=flat(-alpha*asq(j*ib));kk=-a/(alpha*(q+Z));
   life=used(q/asq(q+a*(1-T)),G.life);
   Aff y=a+b*T;
   Aff ex=inv_aff(1-k*y,1-G.l.k*unit(c.a+c.b*G.f.T));
   L2=used(y*ex*(1+ex),G.R2);
   P[0]=Pl;nu[0]=nuL;add[0]=uL;
   P[1]=Ph;nu[1]=nuH;add[1]=uH;
   D[0]=dL;D[1]=dH;H[0]=H0;H[1]=H1;
   ll[0]=lambda;ll[1]=1;
   for(int j=0;j<2;j++){
      Aff v=j?g1:g0,u=j?xi:Aff(0);
      U[j][0]=1+(1-s*.5)*v;U[j][1]=1+vol*v;
      J[j][0]=pre-u-v;J[j][1]=pre-G.l.beta*u-G.l.tau*v;
   }
   Tmax=G.l.top*xi;
 }
 bool test(int maxd=6)const{
  Aff K[2]={range(4.03),range(4.36)};
  for(int im=1;im>=0;--im){
   Aff h=H[im];
   Form geom0=init1+h*geom.zero;
   for(int ip=1;ip>=0;--ip){
     Aff S=ll[ip]*(L-Z*h),N=h-S;
     Form u[4];
     for(int pi=0;pi<2;++pi){
        Aff Y=-P[pi]*q*Z*N-alpha*q*ib*iz;
        Aff X=Y+P[pi]*(1+q);
        Aff e=(1+add[pi]+h*(1+.5*r)-.5*L-asq(a)*P[pi]*N)*ib;
        Form F=pen+nu[pi]*rawA+P[pi]*rawB+kk*tensor(X,Y)+flat(e);
        for(int j=0;j<2;++j)u[2*pi+j]=K[j]*F;
     }
     for(int id=1;id>=0;--id){
       Aff d=D[id],y=asq(a)*N;
       Form basic=init0+d*geom0+flat((pre+(j-d*life)*S)*ib);
       Form slope[4];Aff mix=d*S;
       for(int q=0;q<4;q++)slope[q]=mix*geom.controls[q];
       Form unit=d*rawA+flat((a*iq+h-d*(rcp(Q)+j*iq))*ib);
       Form first=d*(rawB-q*rawA)+flat((a*(h+d*lo)+b*S-d*y)*ib);
       Form second=(d*Tmax)*(Tv-flat(L2*y*ib));
       Form p[12];int n=0;
       for(int b=0;b<2;b++){
         Form used[2]={U[b][0]*unit,U[b][1]*unit};
         for(int j=0;j<2;j++){
           Form t=J[b][j]*first;
           if(b)t=t+flat(xi*ib);
           for(int i=0;i<2;i++){
             Form r=t+used[i];
             p[n++]=r;
             if(b)p[n++]=r+second;
           }
         }
       }
       Cone cone;cone.init(basic,p,n,u,4,slope,4);
       if(!cone.pass(maxd))return false;
     }
   }
  }
  return true;
 }
};
inline bool affine_test(const Stage&g,const Surface&s){
  if(g.a.last)return false;
  try{Full f;f.prepare(g,s);return f.test();}catch(Retry&){return false;}
}
}

