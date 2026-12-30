#pragma once
#include "curve.hpp"
namespace dif {
// y'=(B_1 or -B_1^T)y + f, B_1 w=(1-t)w' + t w(0)/q.
// All linear ODEs at the leading and subsequent orders have this form.
inline Fields evolve(const Vec&init,const Fields&f,int j,bool adj){
 int n=(int)init.size();
 req((int)f.size()>=n&&n>=2,"flow dimensions");
 Fields y(n);
 for(int i=0;i<n;i++){
  req(f[i].j>=j-1,"source regularity");
  y[i]=Path::make(j);
 }
 auto yv=[&](int i,int cell,int k)->I&{return (*y[i].d)[cell][k];};
 int d=adj?-1:1;

 auto coeff=[&](int s){
  I iq=inv(axis[s]),x;
  for(int k=0;k<j;k++){
   x=(yv(adj?1:0,s,k)-x)*iq;
   for(int i=0;i<n;i++){
    I b=f[i].at(s,k);
    if(adj){
     if(i==0)b-=x;
     else b+=i*(yv(i,s,k)-yv(i-1,s,k));
    }else{
     if(i<n-1)b+=(i+1)*yv(i+1,s,k);
     if(i)b-=i*yv(i,s,k);
     if(i==1)b+=x;
    }
    yv(i,s,k+1)=b/(k+1);
   }
  }
 };
 int start=adj?cells:0;
 for(int i=0;i<n;i++)yv(i,start,0)=init[i];
 for(int l=0;l<cells;l++){
  int p=start+l*d,s=cells+1+std::min(p,p+d);
  I step=steps[std::min(p,p+d)],width=d*step,D=hull(I(0),width);
  coeff(p);
  I M=0;
  for(int i=0;i<n;i++)
   M=hull(M,absI(yv(i,p,0))+step*absI(f[i].at(s,0)));
  I R=1-step*(2*n+inv(axis[s]));
  req(R.l.sign()>0,"flow bound");
  I z=M/R;
  for(int i=0;i<n;i++)yv(i,s,0)=hull(-z,z);
  for(int pass=0;pass<6;pass++){
   I x=yv(adj?1:0,s,0)/axis[s];
   for(int i=0;i<n;i++){
    I b=f[i].at(s,0);
    if(adj){
     if(i==0)b-=x;
     else b+=i*(yv(i,s,0)-yv(i-1,s,0));
    }else{
     if(i<n-1)b+=(i+1)*yv(i+1,s,0);
     if(i)b-=i*yv(i,s,0);
     if(i==1)b+=x;
    }
    yv(i,s,0).cut(yv(i,p,0)+D*b);
   }
  }
  coeff(s);
  for(int i=0;i<n;i++){
   I a=yv(i,s,j);
   for(int k=j-1;k>=0;k--)a=yv(i,p,k)+width*a;
   yv(i,p+d,0)=a;
  }
 }
 coeff(start+d*cells);
 for(auto&v:y)v.tight();
 return y;
}
}
