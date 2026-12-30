#pragma once
#include "mesh.hpp"
struct Location {
 int n;
 long nodes=0,boxes=0,leaf=0,iter=0;
 Mesh out;
 explicit Location(int m):n(m),out(Chamber{},n){}
 void add(Mesh&m){
  if(!leaf){out=m;leaf=1;return;}
  auto upd=[](I&x,I y){x=hull(x,y);};
  #define F(f) upd(out.z.f,m.z.f)
  F(r);F(A);F(K);
  #undef F
  for(int i=0;i<=n;i++){
   #define U(f) upd(out.f[i],m.f[i])
   U(q);U(p);U(y);
   if(i<n)U(a);if(i<n-1)U(c);
   #undef U
  }
  ++leaf;
 }
};
