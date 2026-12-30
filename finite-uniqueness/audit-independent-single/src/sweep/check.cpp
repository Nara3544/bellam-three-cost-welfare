// Compare the compressed Hessian against the unsimplified local jet
// recurrences, including the terminal law for the moving free endpoint.
#include "energy.hpp"
#include <random>
using namespace sweep;
static long checks;
static void test(const char*s,I a,I b){
 if(!a.meets(b)){
  a.print("left");b.print("right");puts("");fflush(stdout);
  fail(s);
 }
 ++checks;
}
static void one(I q,I a,I K,I R,I D,I t,I b0,I mass,I cost){
 Model m{q,a,K,R,D,0,0};
 I Z=q+a;
 Measure l{mass,mass*t,mass*sq(t),mass*cube(t),max(t.h,b0.h)};
 I h=inv(Z+b0);
 Measure b{h,h*b0,h*sq(b0),h*cube(b0),l.tau};
 Frame::Field mu{R, D,0};
 auto s=build(0,0,m,l,b,mu,1,cost,mass*(t+Z));
 auto k=iu(m,I(1)),v=iu(m,t),z=iu(m,I(0)),w=iu(m,b0);
 I cc=cost/sq(1-a);
 auto j=egh(m,I(1),k,z),u=egh(m,t,v,z);
 I E=cc+j.e+mass*u.e,G=q*(j.g+mass*u.g),H=sq(q)*(j.h+mass*u.h);
 test("E",s.raw.e,E);
 test("G",s.raw.g,E+G);
 test("H",s.raw.h,E+2*G+H);
 I x=Z*z.I0.dt-z.I0.f;
 test("rI",s.Xr.x,x);
 test("rJ",s.Xr.y,x-q*(Z*z.U0.dt-z.U0.f));
 test("dI",s.Xd.x,-v.I0.dtt);
 test("dJ",s.Xd.y,-v.I0.dtt+q*v.U0.dtt);
 test("bI",s.Y.x,h*w.I0.f);
 test("bJ",s.Y.y,h*(w.I0.f-q*w.U0.f));
 auto check=[&](Row r,I U,I d){
  Model n{q,a,0,U,d,0,0};
  auto kt=iu(n,I(1)),vt=iu(n,t);
  I i=kt.I0.f+mass*vt.I0.f;
  test("aI",r.x,i);
  test("aJ",r.y,i-q*(kt.U0.f+mass*vt.U0.f));
 };
 check(s.B,R,D);
 check(s.Vr,1,0);
 check(s.Vd,0,1);
 check(s.Vd,0,-1);
}
int main(){
 envcheck();std::mt19937_64 mt(28);
 auto f=[&](){return double(mt()>>11)*0x1p-53;};
 for(int i=0;i<4096;i++){
  auto v=[&](int a){return i%5==a?0.:f();};
  double q=.016+.76*f(),a=.18*v(0),K=5*v(1),U=v(2),D=2*v(3);
  double t=.57*v(4),s=.61*f(),m=2*f(),C=8*f();
  one(q,a,K,U,D,t,s,m,C);
 }
 printf("PASS local identities constant D with direct cell jets, 4096 tests, %ld overlaps\n",checks);
}
