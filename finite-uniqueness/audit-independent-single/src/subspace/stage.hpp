#pragma once
#include "form.hpp"
namespace fixed {
struct Part {Triple g;I c;};
inline Part operator+(Part a,Part b){return {a.g+b.g,a.c+b.c};}
inline Part operator*(I k,Part a){return {k*a.g,k*a.c};}
inline Part hull(Part a,Part b){return {hull(a.g,b.g),hull(a.c,b.c)};}
struct Stage {
 Cell a;Prefix l;Suffix f;
 Triple P0,P1,R,A,B,M0;
 I kx,life,R2,lo;
 I duty=I(1)/1000;
 I c=I(4)/5;
 void setup(const Surface&s,const Cell&X) {
   a=X;l.init(a);f.init(a);I q=a.q,Z=a.Z,v=a.a,b=a.b,k=l.k,j=a.del;
   A={inv(sq(Z)),-inv(q*Z),0};
   B={-j,-j,-1};
   I w=inv(1-I(0,k.h)*v),g=w*(1+w);
   R={j*(j*w-(1+v)*g),j*w-(1+v*j)*g,
      w-(1-q+v)*g-q*I(0,k.h)*w*(w+2)};
   I y=unit(v+b*f.T), u=inv(1-k*y);
   R2=y*u*(1+u);
   I p=I(11)/2*j*logweight(j)*(a.logpre+a.logsuf);
   P1={v/sq(Z)-p*sq(1+I(3)/(16*Z)),0,-p};
   I m=-c*sq(j/b);
   P0=both(m);
   kx=-v/(c*(q+Z));
   life=q/sq(q+v*(1-f.T));
   lo=a.L/(Z*a.Q);
   M0={-duty,I(0),-duty};
   if(a.last){
      I t=s.before(a.t,a.w,a.lim);
      M0.x=M0.x-v*t.h/sq(Z);
   }else M0=M0+s.correction(a.t,a.w,a.A,Z,v,a.lim);
 }
 Part Kpart(I P,I nu,I u,I H,I N)const {
   I q=a.q,b=a.b,v=a.a;
   I Y=-P*q*a.Z*N-c*q/(b*a.Z);
   I X=Y+P*(1+q);
   I e=(1+u+H*(1+.5*a.r)-.5*a.L-sq(v)*P*N)/b;
   return {P0+nu*A+P*B+kx*square(X,Y),e};
 }
 Part base(I H,I S,I N,I d,I xi,I U,I J,I T)const {
   I q=a.q,Z=a.Z,b=a.b,v=a.a;
   I y=sq(v)*N;
   I e=xi+U*(v/q+H-d*(1/a.Q+v/(q*Z)))+J*(v*(H+d*lo)+b*S-d*y)-d*T*R2*y;
   return {d*((U-q*J)*A+J*B+T*R),e/b};
 }
 Part rest(I H,I S,I d,Triple t)const {
   return {M0+d*(P1+H*f.geom.start+S*t),
           (a.logpre+(a.del-d*life)*S)/a.b};
 }
 bool check(Part p)const {
   auto [h,e,g]=p.g;I c=p.c.l;
   if(a.last)return (h-2*e*a.del+sq(a.del)*g+c*sq(a.q/a.Z)).l>0;
   if((h+c).l<=0||(g+c).l<=0)return false;
   return ((h+c)*(g+c)-sq(e+c)).l>0;
 }
 bool test(int depth=3,bool silent=true)const {
   I Hs[]={f.H0,f.H1},Ds[]={a.dlo,a.dhi},Ls[]={f.lower,I(1)};
   int nh=a.last?1:2;
   int general=depth>=3?2:1;
   for(int j=0;j<(depth>=1?nh:1);++j){
     I H=depth>=1?Hs[j]:hull(Hs[0],Hs[1]);
     for(int v=0;v<(depth>=2?nh:1);++v){
       I lambda=depth>=2?Ls[v]:hull(Ls[0],Ls[1]);
       I S=a.last?I(0):lambda*pospart(a.L-a.Z*H);
       I N=pospart(H-S);
       Part K1=Kpart(l.Pl,l.kl,l.nl,H,N),K2=Kpart(l.Ph,l.kh,l.nh,H,N);
       for(int g=0;g<(depth>=1?2:1);++g){
          I d=depth>=1?Ds[g]:hull(Ds[0],Ds[1]);
          Part Y[32];int ny=0;
          for(int s=0;s<2;s++){
            I xi=s?l.Rmax:I(0), e=s?l.g1:l.g0;
            I L=a.logpre-xi;
            I us=1+(1-a.s*.5)*e,ue=1+e/(1-l.k*l.z);
            I j0=L-e,j1=a.logpre-l.beta*xi-l.tau*e;
            I tc=l.top*xi;
            bool separate=depth>=2;
            int n=separate?2:1;
            for(int i=0;i<n;i++)
             for(int k=0;k<n;k++)
              for(int m=0;m<(s&&depth>=3?2:1);m++) {
                 I U=separate?(i?us:ue):hull(us,ue);
                 I J=separate?(k?j0:j1):hull(j0,j1);
                 I T=depth>=3?(m?tc:I(0)):hull(I(0),tc);
                 Part p=base(H,S,N,d,xi,U,J,T);
                 Y[ny++]=p;
              }
          }
          if(depth<2){Y[0]=hull(Y[0],Y[1]);ny=1;}
          int nt=depth>=3&&!a.last?4:1;
          for(int u=0;u<nt;u++){
             Triple G=f.geom.values[u];
             if(depth<3)for(int k=1;k<4;k++)G=hull(G,f.geom.values[k]);
             Part R=rest(H,S,d,G);
             for(int o=0;o<general;o++){
                I K=general==1?I(range(4.03).l,range(4.36).h):o?range(4.03):range(4.36);
                for(int i=0;i<general;i++){
                   Part E=R+K*(general==1?hull(K1,K2):i?K1:K2);
                   for(int ii=0;ii<ny;ii++){
                     Part p=E+Y[ii];
                     if(check(p))continue;
                     if(!silent) {
                        std::printf("fail H%d lambda%d d%d G%d K%d P%d pre%d/%d ",j,v,g,u,o,i,ii,ny);
                        p.g.x.print("h");p.g.g.print("e");p.g.y.print("f");p.c.print("sum");std::puts("");
                     }
                     return false;
                   }
                }
             }
          }
       }
     }
   }
   return true;
 }
};
} // namespace fixed
