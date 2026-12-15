// startup_check.cpp
// Standalone rational branch-and-bound proof of the startup inequality.
// Build: g++ -std=c++17 -O3 startup_check.cpp -o startup_check && ./startup_check
// Requires signed __int128; uses no floating point, input files, or third-party libraries.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <vector>
using namespace std;
using I=int64_t;
using W=__int128;
constexpr I U=1000000000LL; // fixed-point denominator
constexpr I A=405*U/100;
constexpr I SAFE=10000000LL*U;
static inline void require(bool v){if(!v){fprintf(stderr,"arithmetic/domain guard failed\n");abort();}}
static inline I checked(W x){require(0<=x && x<SAFE); return I(x);}
static inline I md(I x,I y){require(x>=0 && y>=0);return checked(W(x)*y/U);}
static inline I mu(I x,I y){require(x>=0 && y>=0);return checked((W(x)*y+U-1)/U);}
static inline I dd(I x,I y){require(x>=0 && y>0);return checked(W(x)*U/y);}
static inline I du(I x,I y){require(x>=0 && y>0);return checked((W(x)*U+y-1)/y);}
static inline I cu(I x,I n){require(x>=0 && n>0);return (x+n-1)/n;}
static inline I sd(I x){
    require(x>=0 && x<SAFE); if(!x)return 0;
    const W n=W(x)*U;
    I a=U;
    while(W(a)*a<n)a*=2;
    while(true){I b=(a+I(n/a))/2;if(b>=a)break; a=b;}
    require(W(a)*a<=n && W(a+1)*(a+1)>n);return a;
}
static inline I su(I x){return sd(x)+1;}
// Lower bound exp(x) via nonnegative Taylor terms.
static I el(I x){
    require(x>=0 && x<=2*U); I v=U;
    for(int j=16;j>=1;j--)v=U+md(x,v)/j;
    return v;
}
// Upper bound (exp(x)-1)/x, continuous at 0; Taylor tail from
// x^15/16! bounded by a geometric factor <= 17/15 when x<=2.
static I phi(I x){
    require(x>=0 && x<=2*U); I v=2*U;
    for(int j=16;j>=2;j--)v=U+cu(mu(x,v),j);
    return v;
}
// Upper log(1+l) by dyadic reduction and the atanh series.
// After degree 19, the tail coefficient is <=1/(21*(1-1/9)) <1/16.
static I logone(I l){
    I y=U+l,b=U;int k=0;
    while(y>=2*b){b*=2;k++;}
    I w=du(y-b,y+b),v=mu(w,w),s=U/16;
    for(int j=19;j>=1;j-=2)s=cu(U,j)+mu(v,s);
    return 2*mu(w,s)+k*693147181LL; // same series at 1/3 checks log 2 below
}
static void log2check(){
    // 2*(sum_{j=0}^9 (1/3)^(2j+1)/(2j+1) + (1/3)^21/16).
    // Common denominator 16*3^21*product(odd integers <=19).
    W prod=1,three=1; for(int j=1;j<=19;j+=2)prod*=j;
    for(int j=0;j<21;j++)three*=3;
    W den=16*prod*three, num=prod, power=three/3;
    for(int j=1;j<=19;j+=2){num+=16*(prod/j)*power;power/=9;}
    require(2*num*U<den*693147181);
}
struct Box{I p,P,k,K,r,R,l,L;}; // lower, upper in each coordinate
struct Band{I Slo,Shi,price,error;}; // S endpoints unscaled
static long long nbox,ncell; static int depth;
// For any g in [0,cap] with g<p:
// max beta*d*g/(d+g) - lam*g/(p-g).
// If the derivative at cap is provably positive, use cap. Otherwise
// use the unrestricted supremum d/(p+d)*(sqrt(beta*p)-sqrt(lam))_+^2.
static I optimize(I beta,I d,I p,I cap,I lam){
    if(!d||!cap||mu(beta,p)<=lam)return 0;
    if(cap<p && md(md(sd(beta),d),p-cap)>mu(su(mu(lam,p)),d+cap)){
        I v=du(mu(beta,d),d+cap)-dd(lam,p-cap);
        return mu(cap,max<I>(0,v));
    }
    I t=max<I>(0,su(mu(beta,p))-sd(lam));
    return mu(mu(t,t),du(d,p+d));
}
static bool integral(const Box& b,I beta,I price,I error,int N){
    const auto [p,P,k,K,r,R,l,L]=b;
    const I qhi=du(P,U+r), c=U+qhi, del=du(mu(P,R),U+R);
    I base=md(price,el(k)), lm=md(base,U+dd(U,qhi));
    I rhs=md(base,r)-error+max<I>(0,l-logone(l));
    if(rhs<=0)return false;
    I sum=0;
    for(int i=0;i<N;i++){
        I a=l*i/N, b=l*(i+1)/N,top=cu(L*(i+1),N);
        I corr=U+du(mu(top,top),2*p);
        I cap=del+cu(L*(2*i+1),2*N);
        I v1=cu(L*(N-i),N),v2=cu(L*(N-i-1),N);
        I h1=mu(v1,phi(min(K,du(v1,p)))),h2=mu(v2,phi(min(K,du(v2,p))));
        require(h1>=h2);
        I wt=dd(U+a,2*(U+cu(l*(i+1),N)));
        I h=h1-md(h1-h2,wt);
        I lam=dd(md(lm,md(U+a,U+a)),corr);
        I value=optimize(beta,mu(c,h),P,cap,lam);
        I mult=du(mu(cu(L,N),corr),md(U+a,U+b));
        sum+=mu(mult,value); ncell++;
        if(sum>=rhs)return false;
    }
    return sum<rhs;
}
static bool prove(Box b,Band u,int dep=0){
    ++nbox;depth=max(depth,dep); if(nbox>50000000LL)return false;
    auto &[p,P,k,K,r,R,l,L]=b;
    const I hi=(u.Shi-1)*U,lo=(u.Slo-1)*U;
    if(md(p,U+k)>hi||mu(P,U+K)<lo)return true;
    P=min(P,du(hi,U+k));p=max(p,dd(lo,U+K));if(p>P)return true;
    k=max(k,dd(U+dd(md(U+l,U+A),P),A));
    K=min(K,du(hi,p)-U);if(k>K)return true;
    if(mu(A,K)<=U)return true;
    L=min(L,du(mu(P,mu(A,K)-U),U+A)-U);if(l>L)return true;
    const I expk=el(k), gap=max<I>(0,expk-U-k);
    if(md(U+r,expk)+md(p,gap)>U+A)return true;
    R=min(R,du(U+A-md(p,gap),expk)-U);if(r>R)return true;
    const I beta=du(mu(mu(K,P)-l,U+R),U+R+P);
    const I base=dd(U+dd(md(p,k),U+p),A);
    if(beta<U){
        if(mu(mu(beta,P),L)<md(base,expk))return true;
        if(mu(mu(mu(beta,P),R),U+L)<md(U-beta,l)/2)return true;
        if(!u.error&&mu(mu(beta,P),L)<md(u.price,expk))return true;
    }
    I widths[]={mu(du(P-p,p),14*U/10),du(K-k,k),du(R-r,U/20+r),mu(du(L-l,U/4+l),12*U/10)};
    int j=int(max_element(widths,widths+4)-widths);
    I spread=widths[j];
    int N=spread>15*U/100?4:spread>55*U/1000?8:spread>22*U/1000?16:spread>7*U/1000?32:64;
    I price=max(u.price,base),error=u.price>base?u.error:0;
    if(integral(b,beta,price,error,N))return true;
    if(error&&integral(b,beta,base,0,N))return true;
    if(dep>=68||spread<100){
        if(integral(b,beta,price,error,2048)||(error&&integral(b,beta,base,0,2048)))return true;
        fprintf(stderr,"unresolved at p=%lld k=%lld r=%lld L=%lld (scaled by 1e9)\n",(long long)p,(long long)k,(long long)r,(long long)l);
        return false;
    }
    Box c=b;
    switch(j){
      case 0:P=c.p=(p+P)/2;break;
      case 1:K=c.k=(k+K)/2;break;
      case 2:R=c.r=(r+R)/2;break;
      default:L=c.l=(l+L)/2;
    }
    return prove(b,u,dep+1)&&prove(c,u,dep+1);
}
int main(){
    log2check();
    const vector<Band> bands={{1,20,0,0},{20,24,60*U/100,3*U/100},{24,29,70*U/100,3*U/100},
        {29,30,80*U/100,U/100},{30,32,80*U/100,0},{32,36,90*U/100,0},
        {36,42,U,0},{42,48,115*U/100,0},{48,54,130*U/100,0}};
    bool success=true;
    for(auto u:bands){
        nbox=ncell=depth=0;
        bool ok=prove({8*U/10,43*U,24*U/100,163*U/100,0,41*U/10,0,20*U},u);
        printf("[%lld,%lld] %s  boxes %lld  cells %lld  depth %d\n",(long long)u.Slo,(long long)u.Shi,ok?"PASS":"FAIL",nbox,ncell,depth);
        fflush(stdout);success&=ok;
    }
    if(success)puts("PASS: all nine startup bands");
    return !success;
}
