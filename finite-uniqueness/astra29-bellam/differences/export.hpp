#pragma once
#include "formal.hpp"
namespace dif {
// Decimal endpoints rounded outwards by MPFR. This is a reproducible
// interface to the separate majorant computation, not an input table.
inline void dump(FILE*p,const Formal&o,int groups){
 int N=o.N,D=o.D,G=o.G;
 req(p&&groups>=1&&cells%groups==0&&depth>=3*N+6,"export sizes");
 int J=N+2;
 auto put=[&](const I&x){x.l.finite();x.h.finite();req(mpfr_fprintf(p," %.32RDe %.32RUe",x.l.x,x.h.x)>0,"emit");};
 fprintf(p,"%d %d %d %d %d %d %d\n",N,G,D,cells,depth,groups,J);
 auto scalar=[&](const char*name,const Vec&x){
  fprintf(p,"%s",name);for(const auto&i:x)put(i);fputc('\n',p);
 };
 scalar("r",o.r);scalar("Q",o.Q);scalar("d",o.d);scalar("K",o.K);
 scalar("ell",o.ell);scalar("C",o.C);scalar("mass",o.mass);scalar("c",o.c);scalar("nu",o.nu);
 for(int j=0;j<=groups;j++){
  int l=j?(j-1)*(cells/groups):0,h=j?j*(cells/groups):cells;
  fprintf(p,"band%d",j);put(hull(axis[l],axis[h]));fputc('\n',p);
  auto range=[&](const Path&f,int k){
   I a=f.at(cells+l+1,k);
   for(int i=l+1;i<h;i++)a=hull(a,f.at(cells+i+1,k));
   return a;
  };
  for(int k=0;k<=J;k++){
   auto fun=[&](const char*name,const Fields&f){
    fprintf(p,"%s%d",name,k);for(int i=0;i<=N;i++)put(range(f[i],k));fputc('\n',p);
   };
   auto norm=[&](const char*name,const Rows&a,bool adj){
    fprintf(p,"%s%d",name,k);
    for(int n=0;n<=N;n++){
     I m;
     for(int i=l;i<h;i++){
      I z;
      for(int t=0;t<=D;t++){
       I val=absI(a[n][t].at(cells+1+i,k));
       if(adj)z=hull(z,val);
       else z+=val;
      }
      m=hull(m,z);
     }
     put(m);
    }
    fputc('\n',p);
   };
   fun("H",o.H);fun("v",o.v);norm("w",o.w,false);norm("L",o.lam,true);
  }
  fprintf(p,"b");for(int n=0;n<=N;n++)put(range(o.b[n],0));fputc('\n',p);
 }
 req(fclose(p)==0,"write bounds");
}
}
