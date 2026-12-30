#pragma once
#include "cell.hpp"
#include "moments.hpp"
inline Poly operator/(Poly a,I b){return a*inv(b);}
inline Poly operator+(double a,Poly b){return I(a)+b;}
inline Poly operator+(Poly b,double a){return b+I(a);}
inline Poly operator-(double a,Poly b){return I(a)-b;}
inline Poly operator-(Poly b,double a){return b-I(a);}
inline bool project_pair(const Pair& z,I &ci, I M3, I tau, I beta, I xi){
 auto [q,Z,u,v,U,D,K,Ch,H,M,T]=z;
 if(U.l<=0)return true;
 Poly::tr=tau;Poly t(0,1,0,0),s=1-t;
 Measure l{H,M,T,M3,tau.h};
 I c=q*Z/U,k=K*c,e=D*c*.5;
 beta=cap(u/q,beta);xi=cap(v/Z,xi);
 Poly h=v+(u-v)*t,x=u*(1-v)*s,y=u*(1-v*s);
 Poly Af=invLinear(1,beta*(1-v),t),B=invLinear(1,(1-u)*xi,t),V=invLinear(1,xi,t);
 Poly Rx=1-x*(q+x*.5)*D/U;
 Poly L=Af*B*Rx-h*e*B/Z;
 I L0=1-u*e/Z;
 Poly Zx=1+beta*(t+v*s)*Af;
 Poly Ry=1-y*(q+y*.5)*D/U;
 Poly Yf=invLinear(1+beta,-beta*v,t);
 Poly Ly=Yf*B*Ry-v*s*e*B/Z;
 Poly J=k-v*s*Ly;
 Poly Y=Ry*Yf*(1+beta*v*s*Yf);
 Poly N=L-h*B/Z*(L+e);
 Poly F=t*t*B*(L+e)-s*(t+v*s)*Zx*(L+e)-Z*s*s*L+t*s*V*((1+xi*t*V)*J-v*(Y-t*N));
 Poly diff=t*s*(-(q+2*u+v+sq(u)*(t+v*s)*Af/q)*L)+sq(v)*s*s*t*B/Z*L
        +k*s+s*(t+v*s)*(1-sq(u)*t*Af/q)*e+(s*h-t*t+sq(v)*s*s*t*B/Z)*e+(1-u)*t*s*2*e
        +t*s*V*((xi*s*(1+xi)*V-1)*J+v*(1-u*xi*s)*(Y-N)+v*s*N);
 I num=L0+e+l.apply(F),dif=c*Ch/((1-u)*(1-v))-e+l.apply(diff);
 I den=L0+c*Ch/((1-u)*(1-v))+l.apply(F+diff);
 if(den.l<=0)return true;
 if(!num.low(0)||!dif.low(0))return false;
 if(num.l>0&&!ci.low((I(num.l)/(I(num.l)+dif.h)).l))return false;
 if(dif.l>0&&!ci.high((I(num.h)/(I(num.h)+dif.l)).h))return false;
 return ci.cut(num/den)&&ci.cut(1-dif/den);
}
