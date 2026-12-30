#pragma once
#include "end.hpp"
namespace sweep {
using endbox::Point;
using endbox::M;
// Exact secants to one common midpoint.  Values at that point
// still use outward rounding.  Derivatives are NOT evaluated in floating point.
struct Slope{
 I v,m;
 Point g{};
 Slope()=default;
 Slope(I x):v(x),m(x){}
 Slope(double x):v(x),m(x){}
 Slope(I x,I y):v(x),m(y){}
};
inline Slope operator+(const Slope&a,const Slope&b){Slope c(a.v+b.v,a.m+b.m);for(int i=0;i<M;i++)c.g[i]=a.g[i]+b.g[i];return c;}
inline Slope operator-(const Slope&a,const Slope&b){Slope c(a.v-b.v,a.m-b.m);for(int i=0;i<M;i++)c.g[i]=a.g[i]-b.g[i];return c;}
inline Slope operator*(const Slope&a,const Slope&b){Slope c(a.v*b.v,a.m*b.m);for(int i=0;i<M;i++)c.g[i]=a.g[i]*b.m+a.v*b.g[i];return c;}
inline Slope operator/(const Slope&a,const Slope&b){Slope c(a.v/b.v,a.m/b.m);for(int i=0;i<M;i++)c.g[i]=(a.g[i]-c.m*b.g[i])/b.v;return c;}
inline Slope expI(const Slope&a){
 Slope y(::expI(a.v),::expI(a.m));
 I t=join(::expI((a.m+a.v)*.5),(y.m+y.v)*.5);
 for(int i=0;i<M;i++)y.g[i]=t*a.g[i];return y;
}
inline Slope logI(const Slope&a){
 Slope y(::logI(a.v),::logI(a.m));
 I t=join(inv((a.m+a.v)*.5),(inv(a.m)+inv(a.v))*.5);
 for(int i=0;i<M;i++)y.g[i]=t*a.g[i];return y;
}
inline Slope hc(const Slope&a,const Slope&b){
 Slope y(::hc(a.v,b.v),::hc(a.m,b.m));
 I s=::expI(a.v-b.v);
 I w=join(inv((a.m+a.v)*.5),(inv(a.m)+inv(a.v))*.5);
 I f=y.v+1-(1+b.v)*w,d=(y.v+1-s)/(1+b.v)+s/b.v;
 for(int i=0;i<M;i++)y.g[i]=f*a.g[i]+d*b.g[i];return y;
}
}
