#pragma once
#include "affine.hpp"
#include "projected.hpp"
namespace sweep {
// A pair of transport derivatives. The symbols A,C here stand for
// a (partial_a - (1-t) partial_t), and A + q D_f - q (1-t) partial_t.
struct Flow{
 Poly v,A,C;
 Flow():v(0),A(0),C(0){}
 Flow(Poly p):v(p),A(0),C(0){}
 Flow(Poly p,Poly a,Poly c):v(p),A(a),C(c){}
 Flow(double p):v(p),A(0),C(0){}
};
inline Flow operator+(const Flow&x,const Flow&y){return {x.v+y.v,x.A+y.A,x.C+y.C};}
inline Flow operator-(const Flow&x,const Flow&y){return {x.v-y.v,x.A-y.A,x.C-y.C};}
inline Flow operator*(const Flow&x,const Flow&y){return {x.v*y.v,x.A*y.v+x.v*y.A,x.C*y.v+x.v*y.C};}
inline Flow inverse(const Flow&x,Poly iv){return {iv,-iv*iv*x.A,-iv*iv*x.C};}
struct Remainder{
 Poly I0,J,E,G,H;
 I I1,J1,E1,G1,H1;
 Remainder(I q,I a,I d,I D,I Dp){
    I Z=q+a,b=1-d;
    Poly tt(0,1,0,0),s0=1-tt,x0=s0*a;
    Flow t(tt,-a*s0,-Z*s0),s=1-t,z(Z,a,Z),delta(d,d*b,0);
    Flow x(x0,x0*(1+a),x0*(1+Z)),w(q+x0,x0*(1+a),q+x0*(1+Z));
    Flow iz=inverse(z,inv(Z)),iw=inverse(w,invLinear(q,a,tt));
    Poly Ax=x0*(1+a),Cx=q+Ax;
    Flow avg(D,(Ax+x0*a)*.5*Dp,(Cx+x0*a)*.5*Dp-2*q*D);
    Flow L(.5*D,(2*Ax+a)*(I(1)/6)*Dp,(2*Cx+(q*(1-a)+a))*(I(1)/6)*Dp-q*D);
    Flow B(.5*D,Ax*(I(1)/3)*Dp,(.5*q+Ax*(I(1)/3))*Dp-q*D);
    Poly rx=-x0*(q+x0*.5)*D;
    Flow r(rx,-w.v*Ax*D,-q*(rx+x0*x0*B.v)-w.v*Cx*D);
    Flow i=r*(t*t*iw*iz-(z*s+t*s)*iw*iw)+s*t*avg-delta*t*t*t*L;
    Flow j=-1*r*z*s*t*iw*iw+s*t*avg-t*t*t*L+(s*s*(t+x)+s*t*x*x*iw)*B;
    I a0=a*(q+a*.5)*D/Z,b0=a*.5*D;
    I0=i.v;J=j.v;
    E=i.v+i.A-d*tt*a0;
    G=2*j.v-i.v+j.A-d*tt*b0;
    H=j.v+j.C-tt*b0;
    I1=-d*.5*D;J1=-.5*D;
    E1=I1-d*b*.5*D-d*a*Dp/6-d*a0;
    G1=2*J1-I1-a*Dp/6-d*b0;
    H1=J1-(2*q+q*(1-a)+a)*Dp/6+q*D-b0;
 }
};
}
