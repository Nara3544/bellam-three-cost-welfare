// Backward transport of a finite list of polynomial moments.
// The constant and Q are carried as coordinates 0 and 1. The first
// moment is eliminated using E=Q-q(1+H). The last coordinate is G.
#pragma once
#include "gates.hpp"
namespace moment_ad {
static constexpr int D=10,N=D+3,H=2,G=N-1;
using V=std::array<I,N>;
using Mat=std::array<V,N>;
inline bool zero(I a){return a.l==0&&a.h==0;}
inline V prod(const Mat&A,const V&b){
 V v{};for(int i=H;i<N;i++)for(int j=0;j<G;j++)
  if(!zero(A[i][j])&&!zero(b[j]))v[i]=v[i]+A[i][j]*b[j];
 return v;
}
}
