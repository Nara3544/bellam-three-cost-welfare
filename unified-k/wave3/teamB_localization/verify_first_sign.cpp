// clang++ -std=c++17 -O3 -ffp-contract=off verify_first_sign.cpp && ./a.out
#include <type_traits>
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;
double lo(double x){return nextafter(x,-INFINITY);}
double hi(double x){return nextafter(x,INFINITY);}
struct I{
 double l,h;
 I(double v):l(v),h(v){}
 I(double a,double b):l(a),h(b){}
};
I operator+(I a,I b){return {lo(a.l+b.l),hi(a.h+b.h)};}
I operator-(I a,I b){return {lo(a.l-b.h),hi(a.h-b.l)};}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return {lo(a.l*b.l),hi(a.h*b.h)};
 return {lo(min({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h})),hi(max({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}))};
}
I operator/(I a,I b){if(!(b.l>0))abort();return a*I(lo(1/b.h),hi(1/b.l));}
I log1(I x){I y=x/(2+x),z=y*y,s=0;
 for(int i=31;i>0;i-=2)s=I(1)/i+z*s;
 I tail=1;for(int i=0;i<16;i++)tail=tail*z;
 return 2*y*(s+I(0,tail.h)/(33*(1-z)));
}
I exp1(I x){I s=1;for(int i=10;i;i--)s=1+x*s/i;return s;}
bool check(I a,I r,I u){
 if(u.l>a.h||u.l>=1)return true;
 I k=I(91)/20,t=(exp1(max(0.,lo(a.l-u.l)))/(1-I(u.l))).l;
 I c=(1+r)*t,d=max((I(a.l)*a.l/2).l,((1+r)*(t-1)-a).l);
 if(d.l>(k*r).h||c.l>(k*(a+a*a/4)).h)return true;
 if(!r.l||u.h>=1)return false;
 I R=r+u, L=(u/r+log1(I(max(0.,lo(a.l-u.h)))/R.h)).l;
 I p=a.h,b=r.l,w=u.l;
 static_assert(std::is_same_v<decltype((p*p-w*w)/4-b*(p-w)/2), I>);
 static_assert(std::is_same_v<decltype(I(a.l)*a.l/2), I>);
 static_assert(std::is_same_v<decltype(I(u.h)/r+log1((p-w)/(b+w))), I>);
 I tail=((p*p-w*w)/4-b*(p-w)/2+b*b*log1((p-w)/(b+w))/2).h;
 I g=p+tail;
 if((c+d*L).l>(k*g).h)return true;
 I B=(I(u.h)/r+log1((p-w)/(b+w))+tail/r).h;
 I h=min({(a/r).h,((k*g-c)/d).h,(B+I(max(0.,(k*g-c-d*B).h))/(c*(1+B)*R*R+d)).h});
 if(h.h<L.l)return true;
 I T=((k*g+(1+r+a)*h)/(1+r)).h;
 I e=max(0.,(a-R*h+u*u/r).l);
 I kl=((c+d*L)/g).l;
 I V=max(0.,(h-u/r).h);
 I base=d*V/R-T;
 I f=base+d*(1+R)/(r*r)-k*(1+V)+d*e*(1+2*u)/(R*R);
 if(f.l>0)return true;
 I K(kl.l,k.h);
 if(kl.l>k.h)return true;
 if((base+d*R/(r*r)-T/(1-u)+K*((1+e)/R-1-V)).l>0)return true;
 if((base-T*(1+R)/((1-u)*(1+e))+K*(1/R-V)+d*e*(1+2*u)/(R*R)).l>0)return true;
 I Z=k*g-1-r-a;
 I slope=1/R-u*u/r/R+1/(r+a);
 I J=slope-u*u*(1+g)/(r*r*R)+a/(R*(r+a));
 I v=1+h;
 if(Z.l>0&&J.l>0){
 I z=Z*J, y=a/(1+r);
 I lhs=Z*(slope-1/(1+r))-1;
 if((z-y*v*v).l>=0)return (lhs-z/v-y*v).h<0;
 return lhs.h<0||(I(lhs.h)*lhs.h-4*z*y).h<0;
 }
 return false;
}
long long n=0;
void rec(I a,I r,I u){
 ++n;if(check(a,r,u))return;
 double x=a.h-a.l,y=3*(r.h-r.l),z=1.5*(u.h-u.l);
 if(max({x,y,z})<1e-6){printf("FAIL %.10g %.10g %.10g %lld\n",a.l,r.l,u.l,n);exit(1);}
 if(x>=y&&x>=z){double m=(a.l+a.h)/2;rec({a.l,m},r,u);rec({m,a.h},r,u);}
 else if(y>=z){double m=(r.l+r.h)/2;rec(a,{r.l,m},u);rec(a,{m,r.h},u);}
 else {double m=(u.l+u.h)/2;rec(a,r,{u.l,m});rec(a,r,{m,u.h});}
}
int main(){rec({0.25,2},{0,4},{0,1});printf("PASS %lld\n",n);}
