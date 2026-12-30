#pragma once
#include "shape_witness.hpp"
namespace cert {
inline I xdef(I x){
 return I(max(0.,(-logi(1-I(x.l))-x.l).l),(-logi(1-I(x.h))-x.h).h);
}
// nr moments v_j = mu^nr[t^j], root separate. Geometric final remainder.
template<int N=9>
struct Moments {
 std::array<I,N+1> v{};
 I f(I a, I z,I t)const{
    // ∫nr t/(1-(a/z)t)
    I alpha=a/z;
    I u=v[N]/(1-alpha*t);
    for(int j=N-1;j>0;j--)u=v[j]+alpha*u;
    return u;
 }
 Moments step(I q,I a,I z,I t)const{
    I alpha=a/z;
    require((1-alpha*t).l>0,"witness geometric denominator");
    I w=f(a,z,t);
    Moments u;
    u.v[0]=v[0]+a/q+alpha*w;
    // first branch adds (a+(1-a)t)^n, second adds (a(1-t))^n alpha*t/(1-alpha*t)
    // For the second term expand (1-t)^n and bound the geometric tail on [0,t.h].
    std::array<I,N+1> bin{};
    bin[0]=1;
    for(int n=1;n<=N;n++){
       for(int j=n;j>=1;j--)bin[j]+=bin[j-1];
       I p=0,u0=0;
       for(int j=0;j<=n;j++){
         p+=bin[j]*power(a,n-j)*power(1-a,j)*v[j];
         if(j<N){
           I x=v[N]/(1-alpha*t);
           for(int l=N-1;l>j;--l)x=v[l]+alpha*x;
           u0+=((j%2)?-bin[j]:bin[j])*x;
         }else u0+=((j%2)?-bin[j]:bin[j])*t*v[N]/(1-alpha*t);
       }
       require(narrow(u0,I(0,w.h)),"witness moment");
       u.v[n]=pos(p+power(a,n)*alpha*u0);
    }
    return u;
 }
};
template<int N=9>
inline I precise_witness(double r,const std::vector<double>&a){
 int m=a.size();
 require(r>0&&m>0,"positive witness radius");
 std::vector<I> q={I(r)};
 I C=1+I(r);
 for(I b:a){
    require(b.l>0&&b.h<1,"seed");
    q.push_back(q.back()+b);
    C/=1-b;
 }
 I Q=q.back(),S=1+Q,d=C-S,G=0;
 Moments<N> mu;
 for(int j=m-1;j>=0;--j){
   I z=q[j+1];G+=I(a[j])*(1+mu.v[1]);
   I t=I(0,max(0.,(Q-z).h));
   mu=mu.step(q[j],a[j],z,t);
   for(I v:mu.v)require(!v.empty(),"moment");
 }
 require(G.l>0,"witness G");
 return (S+d*(1+mu.v[0]))/G;
}
}
