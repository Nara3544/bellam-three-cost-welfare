// Fixed-point outward intervals for high-accuracy certificates.
// No external packages. Signed right shift is arithmetic in C++20.
#pragma once
#include "interval.hpp"

struct Dyad{
 using Int=__int128;
 static constexpr Int half=Int(1)<<48,unit=Int(1)<<96,bound=Int(1)<<110;
 Int l,h;
 Dyad():l(0),h(0){}
 Dyad(Int a,Int b):l(a),h(b){
  need(l<=h&&l>-bound&&h<bound,"fixed range");
 }
 Dyad(int n):Dyad(Int(n)*unit,Int(n)*unit){}
 static Dyad point(Int t){return Dyad(t,t);}
 static Dyad exact(double x){
  need(std::isfinite(x)&&std::abs(x)<16384,"dyadic input range");
  double y=std::ldexp(x,96);
  Int t=Int(y);
  need(double(t)==y,"inexact input");
  return point(t);
 }
 I wide() const {
  // Leave an extra ulp for implementations that pick either neighbour.
  return I(dn(dn(std::ldexp(double(l),-96))),up(up(std::ldexp(double(h),-96))));
 }
 Dyad mid() const {return point((l+h)>>1);}
 static Int mag(Int x){return x>=0?x:-x;}
 Int mag()const{return max(mag(l),mag(h));}
 Dyad sym()const{return Dyad(-mag(),mag());}
 static Int lower(Int a,Int b){
  Int A=a>>48,B=b>>48,y=a-A*half,z=b-B*half;
  return A*B+((y*B+z*A+((y*z)>>48))>>48);
 }
 static Dyad inverse(Int x){
  need(x>=unit/64&&x<bound,"fixed denominator");
  // Only a proposal. Verify both inequalities by integer multiplication.
  Int y=Int(std::ldexp(1./std::ldexp(double(x),-96),96));
  need(y>=0&&y<bound,"reciprocal guess");
  Int err=unit-lower(x,y);
  need(mag(err)<unit/1024,"reciprocal residual");
  Int t=y+lower(y,err);
  need(t>1024&&t<bound-1024,"reciprocal range");
  for(Int eps=8;eps<=1024;eps*=2)
   if(lower(x,t-eps)<unit&&lower(x,t+eps)>=unit)return Dyad(t-eps,t+eps);
  fail("fixed reciprocal");
 }
 std::string number(bool high,int length=25)const{
  Int v=high?h:l;need(v>=0,"decimal sign");
  std::string out=std::to_string((int)(v>>96))+".";
  v%=unit;
  for(int j=0;j<length;j++){v*=10;out+=char('0'+(int)(v>>96));v%=unit;}
  if(v&&high){
   int j=(int)out.size()-1;
   while(j>=0){
    if(out[j]!='.'){
     if(out[j]<'9'){out[j]++;return out;}
     out[j]='0';
    }
    --j;
   }
   out="1"+out;
  }
  return out;
 }
 friend Dyad operator+(Dyad a,Dyad b){return {a.l+b.l,a.h+b.h};}
 friend Dyad operator-(Dyad a,Dyad b){return {a.l-b.h,a.h-b.l};}
 friend Dyad operator-(Dyad a){return {-a.h,-a.l};}
 friend Dyad operator*(Dyad a,int b){
  need(-1024<=b&&b<=1024,"integer factor");
  return b>=0?Dyad(a.l*b,a.h*b):Dyad(a.h*b,a.l*b);
 }
 friend Dyad operator*(int a,Dyad b){return b*a;}
 friend Dyad operator*(Dyad a,Dyad b){
  if(a.l==0&&a.h==0)return 0;
  if(b.l==0&&b.h==0)return 0;
  if(a.l>=0){
   if(b.l>=0)return {lower(a.l,b.l),lower(a.h,b.h)+1};
   if(b.h<=0)return {lower(a.h,b.l),lower(a.l,b.h)+1};
   return {lower(a.h,b.l),lower(a.h,b.h)+1};
  }
  if(a.h<=0){
   if(b.l>=0)return {lower(a.l,b.h),lower(a.h,b.l)+1};
   if(b.h<=0)return {lower(a.h,b.h),lower(a.l,b.l)+1};
   return {lower(a.l,b.h),lower(a.l,b.l)+1};
  }
  if(b.l>=0)return {lower(a.l,b.h),lower(a.h,b.h)+1};
  if(b.h<=0)return {lower(a.h,b.l),lower(a.l,b.l)+1};
  return {min(lower(a.l,b.h),lower(a.h,b.l)),max(lower(a.l,b.l),lower(a.h,b.h))+1};
 }
 friend Dyad operator/(Dyad a,Dyad b){
  auto x=inverse(b.h);
  return a*Dyad(x.l,b.l==b.h?x.h:inverse(b.l).h);
 }
};
