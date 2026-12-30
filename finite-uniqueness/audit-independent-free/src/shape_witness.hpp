#pragma once
#include "arithmetic.hpp"
namespace cert {
inline std::pair<double,std::vector<double>> seed(int m){
    std::vector<double> a(m);
    double r=.067872505+.15/m,s=0;
    for(int j=0;j<m;++j){
        double z=double(j)/(m-1);
        a[j]=((((-.28716246*z+.70622857)*z-.36438339)*z-.41972311)*z+.70365062)*z+.32122309;
        if(j==0 && m>=12)a[j]*=.91;
        s+=a[j];
    }
    for(double &b:a)b*=(.572488235-.44/m)/s;
    return {r,a};
}
// root separated from the other atoms. u = integral t^2 dmu_nr.
struct Mass{
    I h,u;
    static Mass end(){return {1,0};}
    Mass left(I Q,I q,I a,I z)const{
        I M=pos(Q-z*h);
        I hnew=(1-a)*h+(1+Q)*a/z+sq(a)/(q*z)*(1+u*I((q/z).l,1.));
        I unew=sq(a)*(h-1)+2*a*(1-a)*M+sq(1-a)*u+sq(a)*a*M*I(0,inv(q).h);
        return {hnew,pos(unew)};
    }
};
inline I witness(int m){
 auto [r,a]=seed(m);
 std::vector<I> q={I(r)};
 I C=1+I(r);
 for(I b:a){
    require(b.l>0&&b.h<1,"seed");
    q.push_back(q.back()+b);
    C/=1-b;
 }
 I Q=q.back(),S=1+Q,d=C-S,G=0;
 Mass mu=Mass::end();
 for(int j=m-1;j>=0;--j){
   I z=q[j+1];G+=I(a[j])*(S-z*mu.h);
   mu=mu.left(Q,q[j],a[j],z);
 }
 require(G.l>0,"witness G");
 return (S+d*mu.h)/G;
}
}
