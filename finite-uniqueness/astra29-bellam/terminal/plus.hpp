#pragma once
#include "../subspace/full.hpp"
namespace fixed {
template<class V> V spread(int id,V t,V w){
  // 1 + the divided difference of a scalar vanishing at t=0 and t=1.
  V x=id>=6?range(.8):(id>=4?range(.48):range(.32));
  V y=id>=6?range(.16):range(.22);
  V u=range(.2);
  return 1+x*(1-2*t-w)+y*(u*(1+u)/((t+u)*(t+w+u))-1);
}

struct Moving: Full {
  Aff factor[2][4],m[2][2];
  bool allocate(int id,const Stage&G) {
     Aff mult=G.l.z.h<=.5?Aff(1):Aff(range(1.2));
     Aff ir=rcp(r),ir1=rcp(1+r),ar=r*ir1;
     Aff L=spread(id,t,w),B=1+g0*vol;
     Aff E=mult*s*ir*iq;
     for(int j=0;j<2;j++){
       Aff K=j?range(4.36):range(4.03);
       Aff fixed=K*alpha*asq(ar/Q)+4*ar-G.duty;
       for(int k=0;k<2;k++){
         Aff d=D[k],R=d*asq(ir),M=K-d*ir;
         m[k][j]=M;
         Aff head=R*L+fixed;
         for(int i=0;i<2;i++){
           Aff term=R*(1-P[i])-M*P[i]+(K*add[i]-(1+d*iq)*B-d*E*(1-P[i]))*ir1;
           Aff budget=head+A*iq*term;
           if(budget.bound().l<=0)return false;
           factor[k][2*i+j]=-a*A/budget;
         }
       }
     }
     return true;
  }
  bool all(int maxd=6)const{
    Aff K[2]={range(4.03),range(4.36)};
    for(int im=1;im>=0;--im){
      Aff h=H[im];
      Form geom0=init1+h*geom.zero;
      for(int ip=1;ip>=0;--ip){
        Aff S=ll[ip]*(L-Z*h),N=h-S;
        Form u[4];Aff vx[2],vy[2];
        for(int pi=0;pi<2;++pi){
           Aff Y=-P[pi]*q*Z*N-alpha*q*ib*iz;
           Aff X=Y+P[pi]*(1+q);
           Aff e=(1+add[pi]+h*(1+.5*r)-.5*L-asq(a)*P[pi]*N)*ib;
           Form F=pen+nu[pi]*rawA+P[pi]*rawB+kk*tensor(X,Y)+flat(e);
           for(int j=0;j<2;++j)u[2*pi+j]=K[j]*F;
           vy[pi]=P[pi]*N;
           vx[pi]=vy[pi]+(nu[pi]-r)*iq*iz;
        }
        for(int id=1;id>=0;--id){
          Aff d=D[id],y=asq(a)*N;
          Form cols[4];
          for(int pi=0;pi<2;pi++)for(int k=0;k<2;k++){
             int i=2*pi+k;
             Aff M=m[id][k];
             cols[i]=u[i]+factor[id][i]*tensor(M*vx[pi]-2*ib,M*vy[pi]-2*ib);
          }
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
          Cone cone;cone.init(basic,p,n,cols,4,slope,4);
          if(!cone.pass(maxd))return false;
        }
      }
    }
    return true;
  }
};
inline bool moving_test(int i,const Stage&g,const Surface&s){
  if(g.a.last)return false;
  try{Moving f;f.prepare(g,s);return f.allocate(i,g)&&f.all();}catch(Retry&){return false;}
}
inline bool moving_direct(int i,const Stage&g,bool silent=true){
  auto &a=g.a;auto&f=g.f;auto&l=g.l;
  I Hs[]={f.H0,f.H1},Ds[]={a.dlo,a.dhi},Ls[]={f.lower,I(1)};
  I r=a.r,q=a.q,ar=r/(1+r),V=spread(i,a.t,a.w),E=(l.z.h<=.5?I(1):range(1.2))*a.s/(r*q);
  I B=1+l.g0/(1-l.k*l.z);
  int nh=a.last?1:2;
  for(int j=0;j<nh;++j)for(int v=0;v<nh;++v){
    I H=Hs[j],S=a.last?I(0):Ls[v]*pospart(a.L-a.Z*H),N=pospart(H-S);
    for(I d:Ds){
       Part y[12];int n=0;
       for(int s=0;s<2;s++){
          I xi=s?l.Rmax:I(0),e=s?l.g1:l.g0;
          I U[]={1+(1-a.s*.5)*e,1+e/(1-l.k*l.z)};
          I J[]={a.logpre-xi-e,a.logpre-l.beta*xi-l.tau*e};
          for(I b:U)for(I j:J)for(int k=0;k<=s;k++)
             y[n++]=g.base(H,S,N,d,xi,b,j,k?l.top*xi:I(0));
       }
       need(n==12,"prefix vertices");
       for(int pi=0;pi<2;pi++){
          I P=pi?l.Ph:l.Pl,nu=pi?l.kh:l.kl,extra=pi?l.nh:l.nl;
          Part core=g.Kpart(P,nu,extra,H,N);
          for(I K:{range(4.03),range(4.36)}){
             I R=d/sq(r),M=K-d/r;
             I budget=R*V+K*g.c*sq(ar/a.Q)+4*ar-g.duty
                  +a.A/q*(R*(1-P)-M*P+(K*extra-(1+d/q)*B-d*E*(1-P))/(1+r));
             if(budget.l<=0){
                if(!silent)show(budget,"budget");
                return false;
             }
             I Y=M*P*N-2/a.b,X=Y+M*(nu-r)/(q*a.Z);
             Part T=K*core;
             T.g=T.g-(a.a*a.A/budget)*square(X,Y);
             for(int u=0;u<(a.last?1:4);u++){
                Part G=g.rest(H,S,d,f.geom.values[u])+T;
                for(auto b:y){
                   Part p=G+b;
                   if(g.check(p))continue;
                   if(!silent){
                     show(budget,"budget");
                     p.g.x.print("h");p.g.g.print("e");p.g.y.print("f");p.c.print("sum");
                     std::puts("");
                   }
                   return false;
                }
             }
          }
       }
    }
  }
  return true;
}
}

