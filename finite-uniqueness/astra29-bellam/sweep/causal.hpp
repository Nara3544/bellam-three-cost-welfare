#pragma once
#include "corridor.hpp"
namespace sweep {
// For each earlier forcing retain upper bounds on the two responses,
// sharing the scale e^(q-r), e^(2(q-r)). Accumulate their Gram matrix.
struct Causal{
 using V=std::array<I,3>;
 using B=std::array<V,4>;
 Corridor& c;
 std::vector<B> rate;
 Vec cost;
 V gram{};
 Causal(Corridor&x):c(x),rate(x.n),cost(x.n){}
 B next(int j,I q,I a,I xr,I xd){
    return data(c.A*c.cell[j].t,q,a,xr,xd);
 }
 B data(I t,I q,I a,I xr,I xd){
    I h=t+a;
    I b=(q+a*.5)*expI(-t);
    I f=Column::rate(expI(-pos(c.A-h)-c.x));
    I k=2*a*f/(q*(q+a)),d=k*a*(q+a*.5)*expI(2*a);
    I y=k*expI(t+2*a),w=1+a*d;
    I x=expI(h)*root(xr),z=expI(2*h)*root(xd);
    return B{{{0,y,a*sq(y)},{2*b,d+a*b*y,2*y*w},
              {a*sq(b),b*w,d*(2+a*d)},{a*sq(x),a*x*z,a*sq(z)}}};
 }
 void scatter(int j,int end,const B&r){
   for(int i=j;i<=end;i++)for(int h=0;h<4;h++)for(int k=0;k<3;k++)
     rate[i][h][k].h=max(rate[i][h][k].h,r[h][k].h);
 }
 bool advance(int j){
   auto &r=rate[j];I dx=c.length(j);
   V w=gram,src=r[3];
   for(int k=0;k<3;k++)w[k]=w[k]+dx*src[k].h;
   auto apply=[&](V a){
     V v{};for(int k=0;k<3;k++)for(int h=0;h<3;h++)v[k]=v[k]+dx*r[h][k].h*a[h];
     return v;
   };
   auto norm=[](V a){return max({a[0].h,a[1].h,a[2].h});};
   double b=norm(apply(V{1,1,1}));
   if(b>=1)return false;
   V inc=w;
   for(int h=0;h<5;h++){
     inc=apply(inc);
     for(int k=0;k<3;k++)w[k]=w[k]+inc[k];
   }
   I tail=I(norm(apply(inc)))/(1-I(b));
   for(int k=0;k<3;k++)gram[k]=w[k]+tail;
   return true;
 }
 void output(int j,int end,I a,I vr,I vd){
   I e=expI(-c.A*c.cell[j].t),x=e*root(vr),y=sq(e)*root(vd);
   I b=a*(sq(x)*gram[0]+2*x*y*gram[1]+sq(y)*gram[2]);
   for(int i=j;i<=end;i++)cost[i].h=max(cost[i].h,b.h);
 }
 I bound()const{
   I b=0;for(int i=0;i<c.n;i++)b=b+c.length(i)*cost[i].h;
   return root(2*b);
 }
};
}
