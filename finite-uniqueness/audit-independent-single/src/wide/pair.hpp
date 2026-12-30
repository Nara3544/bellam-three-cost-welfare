#pragma once
#include "affine.hpp"
namespace wide {
using Matrix=std::array<std::array<A,4>,4>;
struct Data{
  A r,B,a,b,S,R,D,Q,C,d,E,logp,P,W,M2,is,ir,ih,ia,ib;
  Data(A r_,A B_,A a_,A b_): r(r_),B(B_),a(a_),b(b_),S(r+B),R(S+a),D(a+b),Q(S+D),
     C((1+r)*expo(B)/((1-a)*(1-b))),d(C-1-Q),E(expo(-B)),
     logp(natural(S)-natural(r)),P(integ(r,S,1)),W(integ(r,S,-1)),M2(mass(r,S)),
     is(inverse(S)),ir(inverse(r)),ih(inverse(R)),ia(inverse(1-a)),ib(inverse(1-b)){}
};
struct Pair{
  const Data&z;
  A h,Y,Z,J,Jp,T[2],Ts[2],Taa,Tab;
  A m[2],mr[2],mrr[2],ms[2],mrs[2],mi[2][2],mri[2][2],p[2],u[2],v[2],ps[2],us[2],vs[2];
  A K;
  Pair(const Data& d0,I k):z(d0),K(k){
    const auto& [r,B,a,b,S,R,D,Q,C,d,E,l,P,W,M2,is,ir,ih,ia,ib]=z;
    A is2=is*is,ih2=ih*ih;
    h=a*is+b*ih;Y=a*b*ih;Z=h-Y;
    T[0]=is-b*ih2;T[1]=ih;
    Taa=2*b*ih2*ih;
    Tab=-ih2;
    Ts[0]=Taa-is2;Ts[1]=Tab;
    J=(1+Y)*is-a*is2-b*ih2;
    Jp=-(1+Y)*is2-Y*is*ih+2*a*is2*is+Taa;
    A N=1+l-(1+S)*W,L=(l-W)*is;
    m[0]=(1+Q)*P+E*(1+h);
    m[1]=1+l+M2+D*W+N*h;
    ms[0]=P+E*J;
    ms[1]=N*J+W-Y*L;
    mr[0]=m[0]-(1+Q)*ir;
    mr[1]=-(1+l-P+Y+(1-E)*Z)*ir;
    mrr[0]=mr[0]+(1+Q)*ir*ir;
    mrr[1]=(P+E*Z-mr[1])*ir;
    A f=1-(1+S)*E;
    mrs[0]=ms[0]-ir;
    mrs[1]=-(f*J+E-(1-E)*Y*is)*ir;
    for(int i=0;i<2;i++){
       mi[i][0]=P+E*T[i];
       mi[i][1]=W+N*T[i];
       mri[i][0]=mi[i][0]-ir;
       mri[i][1]=-(f*T[i]+E)*ir;
    }
    p[0]=K*l-(d+K*(1-r))*P;
    p[1]=K*(1-E)-d*W;
    A w1=K*B-d*l-p[1];
    u[0]=K*(S-1)+(d+K*(1-r))*E;
    u[1]=d+S*p[1]-w1;
    v[0]=K;v[1]=K-w1*is;
    ps[0]=K-u[0]*is;
    ps[1]=K-d*is-p[1];
    us[0]=K*S-u[0];
    us[1]=K*S-d-S*p[1];
    vs[0]=0;vs[1]=(w1-S*p[1])*is2;
  }
  Matrix form(bool hat,double beta=.25)const{
    const auto& [r,B,a,b,S,R,D,Q,C,d,E,l,P,W,M2,is,ir,ih,ia,ib]=z;
    auto mix=[&](const A*x){return hat?x[1]:x[0]-beta*x[1];};
    double sig=hat?1.:1-beta;
    A M=mix(m),Mr=mix(mr),Ms=mix(ms),P0=mix(p),P1=mix(ps),U=mix(u),Us=mix(us);
    A V=mix(v),Vs=mix(vs);
    A Xs=U*J-P0-sig*K-V*Y;
    A Xss=Us*J+U*Jp-P1-Vs*Y+V*Y*ih;
    A g=C/(1+r),dr=-r*g,ds=C-1,dk=d-K*r;
    A fr=dr*M+dk*Mr,fs=sig+ds*M+Xs;
    Matrix x;
    x[0][0]=(r-1)*g*M+(2*dr-K)*Mr+dk*mix(mrr)+(fr+fs)/(1+r);
    x[0][1]=dr*(M+Ms)+ds*Mr+dk*mix(mrs);
    x[1][1]=C*M+2*ds*Ms+Xss;
    A t[2]={ia,ib},m0[2]={mix(mi[0]),mix(mi[1])};
    for(int i=0;i<2;i++){
      A di=C*t[i]-1;
      x[0][i+2]=dr*(t[i]*M+m0[i])+di*Mr+dk*mix(mri[i]);
      x[1][i+2]=C*t[i]*M+di*Ms+ds*m0[i]+Us*T[i]+U*Ts[i]-P1;
      for(int j=i;j<2;j++){
        A aij=i==0?(j==0?Taa:Tab):A(0);
        A y=C*M*t[i]*t[j]+di*m0[j]+(C*t[j]-1)*m0[i]+U*aij;
        if(i==j)y=y+(M+sig*(K-1)+P0-U*T[i])*t[i];
        x[i+2][j+2]=y;
      }
    }
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)x[i][j]=x[j][i];
    return x;
  }
};
}

