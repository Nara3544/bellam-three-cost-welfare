// Included by dyadic.py in a copy of interval.hpp after up() and dn().
// Bound each elementary operation by comparing exact signed binary integers.
#pragma once
namespace dy {
using Big=unsigned __int128;
using Signed=__int128;
inline std::uint64_t adds=0,muls=0,divs=0,roots=0,logs=0;
struct Report{
 ~Report(){
  fprintf(stderr,"DYAD add=%llu mul=%llu div=%llu sqrt=%llu log=%llu\n",
    (unsigned long long)adds,(unsigned long long)muls,(unsigned long long)divs,
    (unsigned long long)roots,(unsigned long long)logs);
 }
};
inline Report report;
struct Parts {
 U64 m;int e;bool neg;
 explicit Parts(double a){
  U64 b=std::bit_cast<U64>(a);neg=(b>>63)!=0;
  int k=int((b>>52)&2047);
  need(k!=2047,"nonfinite integer audit");
  m=b&((U64(1)<<52)-1);
  if(k)m|=U64(1)<<52;
  e=(k?k:1)-1075;
 }
};
// sign(x*2^e-y*2^f), x at most 125 bits, y at most 53 bits.
inline int absolute(Big x,int e,U64 y,int f){
 if(!x||!y)return int(x!=0)-int(y!=0);
 if(e<=f){
  int k=f-e;if(k>=128)return -1;
  Big t=x>>k;
  if(t!=y)return t<y?-1:1;
  return int(x!=(Big(y)<<k));
 }
 int k=e-f;if(k>=64)return 1;
 U64 t=y>>k;
 if(t!=x)return x<t?-1:1;
 return -int((x<<k)!=y);
}
inline int compare(bool neg,Big x,int e,Parts y){
 if(neg!=y.neg)return (x||y.m)?(neg?-1:1):0;
 int c=absolute(x,e,y.m,y.e);
 return neg?-c:c;
}
inline int product(double a,double b,double c){
 Parts x(a),y(b),z(c);
 return compare(x.neg!=y.neg,Big(x.m)*y.m,x.e+y.e,z);
}
inline int sum(double a,double b,double c){
 Parts x(a),y(b),z(c);
 if(x.e<y.e)std::swap(x,y);
 int k=x.e-y.e;
 if(k>70){
  // x nonzero, |y| < 2^(x.e-17). No different binary64 value
  // lies strictly between x and x+y.
  int f=compare(x.neg,x.m,x.e,z);
  return (f||!y.m)?f:(y.neg?-1:1);
 }
 Signed u=Signed(Big(x.m)<<k),v=Signed(y.m);
 Signed t=(x.neg?-u:u)+(y.neg?-v:v);
 return compare(t<0,Big(t<0?-t:t),y.e,z);
}
inline double lowerAdd(double a,double b){
 double v=dn(a+b);++adds;need(sum(a,b,v)>=0,"lower sum");return v;
}
inline double upperAdd(double a,double b){
 double v=up(a+b);++adds;need(sum(a,b,v)<=0,"upper sum");return v;
}
inline double lowerMul(double a,double b){
 double v=dn(a*b);++muls;need(product(a,b,v)>=0,"lower product");return v;
}
inline double upperMul(double a,double b){
 double v=up(a*b);++muls;need(product(a,b,v)<=0,"upper product");return v;
}
inline double lowerDiv(double a,double b){
 double v=dn(a/b);++divs;need(b>0&&product(v,b,a)<=0,"lower quotient");return v;
}
inline double upperDiv(double a,double b){
 double v=up(a/b);++divs;need(b>0&&product(v,b,a)>=0,"upper quotient");return v;
}
inline double lowerSqrt(double x){
 if(x<=0)return 0;
 double v=dn(std::sqrt(x));++roots;need(v>=0&&product(v,v,x)<=0,"lower square root");return v;
}
inline double upperSqrt(double x){
 double v=up(std::sqrt(x));++roots;need(v>=0&&product(v,v,x)>=0,"upper square root");return v;
}
inline void rangeReduce(double x,double f,int k){
 ++logs;Parts a(x),b(f);need(k>=-2000&&k<=2000&&x>0&&.75<=f&&f<1.5&&
  !absolute(a.m,a.e,b.m,b.e+k),"log reduction dyadic equality");
}
}
