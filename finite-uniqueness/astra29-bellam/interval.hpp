// Small closed intervals. Compile C++20 without fast-math and with FMA contraction off.
#pragma once
#include <cmath>
#include <cfloat>
#ifdef __FAST_MATH__
#error "Use strict binary64 arithmetic"
#endif
static_assert(FLT_EVAL_METHOD==0);
#include <algorithm>
#include <limits>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <cfenv>
#include <string>
using std::min;
using std::max;
[[noreturn]] inline void fail(const char *s){std::fprintf(stderr,"ABORT %s\n",s);std::abort();}
inline void need(bool ok,const char *s){if(!ok)fail(s);}
using U64=std::uint64_t;
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
inline double up(double x){
 if(!std::isfinite(x))fail("nonfinite");
 if(x==0.)return std::numeric_limits<double>::denorm_min();
 double y=std::bit_cast<double>(std::bit_cast<U64>(x)+(x>0?1:U64(-1)));
 if(!std::isfinite(y))fail("overflow");
 return y;
}
inline double dn(double x){return -up(-x);}
inline void envcheck(){
 need(std::fegetround()==FE_TONEAREST,"rounding");
 volatile double z=std::numeric_limits<double>::min(),half=.5;
 volatile double tiny=std::numeric_limits<double>::denorm_min();
 need(z*half>0 && tiny+tiny>tiny && up(0.)==tiny && up(-1.)<0,"IEEE subnormal");
 need(up(1.)==1.+std::numeric_limits<double>::epsilon()&&dn(1.)==1.-std::numeric_limits<double>::epsilon()*.5,"IEEE format");

}
struct I{
 double l,h;
 I():l(0),h(0){}
 I(double x):l(x),h(x){}
 I(double x,double y):l(x),h(y){if(!(l<=h))fail("interval inverted");}
 double mid() const{return (l+h)*.5;}
 double wid() const{return up(h-l);}
 double mag() const{return max(std::abs(l),std::abs(h));}
 double mig() const{return max(0.,max(l,-h));}
 bool has(double x)const{return l<=x&&x<=h;}
 bool has(I x)const{return l<=x.l&&x.h<=h;}
 bool meets(I x)const{return l<=x.h&&x.l<=h;}
 bool cut(I x){ if(!meets(x))return false; l=max(l,x.l); h=min(h,x.h); return true;}
 bool low(double x){if(x>h)return false;l=max(l,x);return true;}
 bool high(double x){if(x<l)return false;h=min(h,x);return true;}
 void print(const char *name="")const{std::printf("%s[%.17g,%.17g] ",name,l,h);}
};
inline I range(double x){return {dn(x),up(x)};}
inline I ball(double x){return {-x,x};}
inline I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
inline I cap(I a,I b){return {max(a.l,b.l),min(a.h,b.h)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator*(I a,I b){
 double ll=a.l*b.l,lh=a.l*b.h,hl=a.h*b.l,hh=a.h*b.h;
 return {dn(min(min(ll,lh),min(hl,hh))),up(max(max(ll,lh),max(hl,hh)))};
}
inline I operator*(I a,double b){
 double x=a.l*b,y=a.h*b;return b>=0?I(dn(x),up(y)):I(dn(y),up(x));
}
inline I operator*(double a,I b){return b*a;}
inline I inv(I a){if(a.l<=0)fail("denominator");return {dn(1/a.h),up(1/a.l)};}
inline I operator/(I a,I b){return a*inv(b);}
inline I sq(I a){return {max(0.,dn(a.mig()*a.mig())),up(a.mag()*a.mag())};}
inline I cube(I a){return sq(a)*a;}
inline I powi(I a,int n){ if(n<0)return inv(powi(a,-n)); I b=1;while(n){if(n&1)b=b*a;n>>=1;if(n)a=sq(a);}return b; }
inline I root(I a){if(a.h<0)fail("negative radicand");return {a.l<=0?0.:dn(std::sqrt(a.l)),up(std::sqrt(a.h))};}
inline I nonneg(I a){return {max(0.,a.l),a.h};}
inline I pospart(I a){return {max(0.,a.l),max(0.,a.h)};}
inline I expPoint(double x){
 need(std::abs(x)<=32,"exponential"); I y=I(x)*(1./128),v=I(.98,1.02); // tail factor at order 15
 for(int i=15;i>0;--i)v=1+v*y/i;
 for(int i=0;i<7;i++)v=sq(v);
 return v;
}
inline I expI(I x){return {expPoint(x.l).l,expPoint(x.h).h};}
inline I logPoint(double x){
 need(x>0&&std::isfinite(x),"logarithm");
 int k;double f=std::frexp(x,&k);if(f<.75){f*=2;--k;}
 I y=(I(f)-1)/(I(f)+1); I v=sq(y);need(v.h<.05,"atanh");
 I sum=I(0,.05); // at power y^24: 1/25+v/27+... <= .05
 for(int j=11;j>=0;--j)sum=I(1)/(2*j+1)+v*sum;
 return 2*y*sum+k*I(0.6931471805599452,0.6931471805599454);
}
inline I logI(I x){return {logPoint(x.l).l,logPoint(x.h).h};}
inline I ell(I a){return -logI(1-a);}
inline I excessPoint(double a){  // -log(1-a)-a
 if(a==0)return 0;
 if(a>.1)return ell(a)-a;
 need(a>=0,"negative hazard");I s(0,.125);
 for(int n=12;n>=2;--n)s=I(1)/n+a*s;
 return sq(I(a))*s;
}
inline I excess(I a){return {excessPoint(a.l).l,excessPoint(a.h).h};}
inline double lower(I a){return a.l;}
inline double upper(I a){return a.h;}
inline void show(I a,const char *s=""){a.print(s);std::puts("");}
using Vec=std::vector<I>;
inline I operator+(double a,I b){return I(a)+b;}
inline I operator+(I a,double b){return a+I(b);}
inline I operator-(double a,I b){return I(a)-b;}
inline I operator-(I a,double b){return a-I(b);}
