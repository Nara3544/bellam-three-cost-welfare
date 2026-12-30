// Testing only. Emit dyadic endpoints for comparison with rational functions.
#include "energy.hpp"
using namespace sweep;
static I get(){
 double v=0;
 need(scanf("%lf",&v)==1&&std::isfinite(v),"test input");
 return v;
}
static void emit(I x){printf(" %a %a",x.l,x.h);}
int main(){
 envcheck();int count;
 need(scanf("%d",&count)==1,"count");
 for(int i=0;i<count;++i){
    I q=get(),a=get(),K=get(),R=get(),b=get(),c=get(),d=get();
    I t=get(),v=get(),mass=get();
    I w(0,max(t.h,v.h));
    I z(0,(a+(1-a)*w).h),D=b+z*(c+d*z),Dp=c+2*d*z;
    Model m{q,a,K,R,D,Dp,2*d};
    I Z=q+a;
    Measure l{mass,mass*t,mass*sq(t),mass*cube(t),w.h};
    I h=inv(Z+v);
    Measure g{h,h*v,h*sq(v),h*cube(v),w.h};
    Slice s=build(0,0,m,l,g,{R,D,0},1,0,mass*(t+Z));
    for(I x:{s.raw.e,s.raw.g,s.raw.h,s.Xr.x,s.Xr.y,s.Xd.x,s.Xd.y,s.Y.x,s.Y.y,
             s.B.x,s.B.y,s.Vr.x,s.Vr.y,s.Vd.x,s.Vd.y})emit(x);
    puts("");
 }
}
