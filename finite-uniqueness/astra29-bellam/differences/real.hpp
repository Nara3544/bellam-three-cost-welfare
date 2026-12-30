#pragma once
#include <mpfr.h>
#include <cmath>
#include <cassert>
#include <cstdlib>
#include <cstdio>
#include <algorithm>
#include <array>
#include <string>
#include <vector>
#include <limits>
namespace dif {
inline void req(bool b,const char *s){if(!b){std::fprintf(stderr,"FAILED %s\n",s);std::abort();}}
#ifndef BITS
#define BITS 256
#endif
constexpr auto down=MPFR_RNDD, up=MPFR_RNDU, same=MPFR_RNDN;
struct R {
 mpfr_t x;
 R(){mpfr_init2(x,BITS);mpfr_set_zero(x,1);}
 R(const R&r):R(){mpfr_set(x,r.x,same);}
 R(R&& r)noexcept:R(){mpfr_swap(x,r.x);}
 R&operator=(const R&r){mpfr_set(x,r.x,same);return *this;}
 R&operator=(R&&r)noexcept{mpfr_swap(x,r.x);return *this;}
 ~R(){mpfr_clear(x);}
 void finite()const{req(mpfr_number_p(x),"finite MPFR");}
 int sign()const{finite();return mpfr_sgn(x);}
 bool operator<(const R&r)const{return mpfr_less_p(x,r.x);}
 bool operator<=(const R&r)const{return mpfr_lessequal_p(x,r.x);}
};
struct I {
 R l,h;
 I()=default;
 I(double d){req(std::isfinite(d),"finite literal");mpfr_set_d(l.x,d,down);mpfr_set_d(h.x,d,up);}
 I(int d):I(double(d)){}
 I(const R&x):l(x),h(x){}
 I(const R&a,const R&b):l(a),h(b){req(l<=h,"interval orientation");}
 static I dec(const char*s){
  I r;
  req(!mpfr_set_str(r.l.x,s,10,down)&&!mpfr_set_str(r.h.x,s,10,up),"parse decimal");
  return r;
 }
 bool zero() const {return mpfr_zero_p(l.x)&&mpfr_zero_p(h.x);}
 bool contains0() const {return l.sign()<=0&&h.sign()>=0;}
 double mag() const {return std::max(std::abs(mpfr_get_d(l.x,MPFR_RNDA)),std::abs(mpfr_get_d(h.x,MPFR_RNDA)));}
 double low()const{return mpfr_get_d(l.x,down);}
 double high()const{return mpfr_get_d(h.x,up);}
 double rad2()const{R t;mpfr_sub(t.x,h.x,l.x,up);return mpfr_get_d(t.x,up);}
 I mid() const {R t;mpfr_add(t.x,l.x,h.x,same);mpfr_div_2ui(t.x,t.x,1,same);return t;}
 I& cut(const I& y){
  if(l<y.l)l=y.l;
  if(y.h<h)h=y.h;
  req(l<=h,"empty cut");
  return *this;
 }
 void print(const char*name="",int n=14)const{mpfr_printf("%s[%.*RDe,%.*RUe]",name,n,l.x,n,h.x);}
 I& operator+=(const I&b){mpfr_add(l.x,l.x,b.l.x,down);mpfr_add(h.x,h.x,b.h.x,up);return *this;}
 I& operator-=(const I&b){
  if(&b==this){I v=b;return *this-=v;}
  mpfr_sub(l.x,l.x,b.h.x,down);mpfr_sub(h.x,h.x,b.l.x,up);return *this;
 }
};
inline I hull(const I&x,const I&y){return {std::min(x.l,y.l),std::max(x.h,y.h)};}
inline I operator+(const I&x,const I&y){I r;mpfr_add(r.l.x,x.l.x,y.l.x,down);mpfr_add(r.h.x,x.h.x,y.h.x,up);return r;}
inline I operator-(const I&x,const I&y){I r;mpfr_sub(r.l.x,x.l.x,y.h.x,down);mpfr_sub(r.h.x,x.h.x,y.l.x,up);return r;}
inline I operator-(const I&x){I r;mpfr_neg(r.l.x,x.h.x,down);mpfr_neg(r.h.x,x.l.x,up);return r;}
inline I operator*(const I&a,const I&b){
 I r;
 if(a.zero()||b.zero())return r;
 auto set=[&](const R&x,const R&y,const R&X,const R&Y){
  mpfr_mul(r.l.x,x.x,y.x,down);mpfr_mul(r.h.x,X.x,Y.x,up);
 };
 if(a.l.sign()>=0){
  if(b.l.sign()>=0)set(a.l,b.l,a.h,b.h);
  else if(b.h.sign()<=0)set(a.h,b.l,a.l,b.h);
  else set(a.h,b.l,a.h,b.h);
 }else if(a.h.sign()<=0){
  if(b.l.sign()>=0)set(a.l,b.h,a.h,b.l);
  else if(b.h.sign()<=0)set(a.h,b.h,a.l,b.l);
  else set(a.l,b.h,a.l,b.l);
 }else{
  if(b.l.sign()>=0)set(a.l,b.h,a.h,b.h);
  else if(b.h.sign()<=0)set(a.h,b.l,a.l,b.l);
  else {
   set(a.l,b.h,a.l,b.l);
   R t;mpfr_mul(t.x,a.h.x,b.l.x,down);if(t<r.l)r.l=t;
   mpfr_mul(t.x,a.h.x,b.h.x,up);if(r.h<t)r.h=t;
  }
 }
 return r;
}
inline I operator*(const I&a,int b){
 I r;
 mpfr_mul_si(r.l.x,b>=0?a.l.x:a.h.x,b,down);
 mpfr_mul_si(r.h.x,b>=0?a.h.x:a.l.x,b,up);
 return r;
}
inline I operator*(int b,const I&a){return a*b;}
inline I operator*(const I&a,double b){return a*I(b);}
inline I operator*(double b,const I&a){return a*I(b);}
inline I operator/(const I&a,int b){
 req(b>0,"positive integer denominator");
 I r;
 mpfr_div_ui(r.l.x,a.l.x,b,down);mpfr_div_ui(r.h.x,a.h.x,b,up);return r;
}
inline I inv(const I&a){
 req(!a.contains0(),"reciprocal");
 I r;
 mpfr_ui_div(r.l.x,1,a.h.x,down);mpfr_ui_div(r.h.x,1,a.l.x,up);return r;
}
inline I operator/(const I&a,const I&b){return a*inv(b);}
inline I operator/(const I&a,double b){return a/I(b);}
inline I exp(const I&a){I r;mpfr_exp(r.l.x,a.l.x,down);mpfr_exp(r.h.x,a.h.x,up);return r;}
inline I sqrt(const I&a){req(a.l.sign()>0,"positive root");I r;mpfr_sqrt(r.l.x,a.l.x,down);mpfr_sqrt(r.h.x,a.h.x,up);return r;}
inline I log(const I&a){req(a.l.sign()>0,"log domain");I r;mpfr_log(r.l.x,a.l.x,down);mpfr_log(r.h.x,a.h.x,up);return r;}
inline I eiMinus(const I&a){
 req(a.l.sign()>0,"Ei domain");I v=-a,r;
 // Ei(-a) increases in a for a>0.
 mpfr_eint(r.l.x,v.h.x,down);mpfr_eint(r.h.x,v.l.x,up);return r;
}
inline I power(I a,int n){I r=1;while(n>0){if(n&1)r=r*a;n>>=1;if(n)a=a*a;}return r;}
inline I absI(const I&v){if(v.l.sign()>=0)return v;if(v.h.sign()<=0)return -v;I r;r.h=std::max(v.h,(-v).h);return r;}
using Vec=std::vector<I>;
using Matrix=std::vector<Vec>;
inline Vec solve(Matrix a,Vec z){
 int n=(int)z.size();
 for(int j=0;j<n;j++){
  int pi=-1;
  for(int i=j;i<n;i++)if(!a[i][j].contains0()&&(pi<0||a[i][j].mag()>a[pi][j].mag()))pi=i;
  req(pi>=0,"matrix pivot");
  std::swap(a[j],a[pi]);std::swap(z[j],z[pi]);
  auto m=inv(a[j][j]);z[j]=z[j]*m;
  for(int k=j+1;k<n;k++)a[j][k]=a[j][k]*m;
  for(int i=0;i<n;i++)if(i!=j){
   z[i]-=a[i][j]*z[j];
   for(int k=j+1;k<n;k++)a[i][k]-=a[i][j]*a[j][k];
  }
 }
 return z;
}
inline void init(){
 req(BITS>=64,"precision");
 mpfr_clear_flags();
 setvbuf(stdout,nullptr,_IOLBF,1024);
 printf("MPFR %s, bits=%d\n",mpfr_get_version(),BITS);
}
inline void finish(){req(!mpfr_nanflag_p()&&!mpfr_overflow_p()&&!mpfr_underflow_p()&&!mpfr_divby0_p()&&!mpfr_erangeflag_p(),"arithmetic flags");}
}
