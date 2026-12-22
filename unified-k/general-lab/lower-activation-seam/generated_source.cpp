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
constexpr I A=4075*U/1000;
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
static I low_mass,box_mass,box_x,box_w;
static bool integral(const Box& b,I beta,I price,I error,int N){
    const auto [p,P,k,K,r,R,l,L]=b;
    const I qhi=du(P,U+r), c=U+qhi, del=du(mu(P,R),U+R);
    I J=max<I>(0,md(p,k)-L);I massfloor=el(k), tail=md(dd(md(J,J),214*P),U+dd(2*J,321*P)), qlow=dd(p,U+R);
    if(qlow>L+U/100) for(I dcut:{100000000LL,250000000LL,500000000LL,1000000000LL}){
        I xp=U+dd(md(P,k)+4037000000-dcut,U+P);
        I wlog=dd(xp-U,xp+U);
        I vlog=md(wlog,wlog);
        I tlog=max<I>(0,2*md(wlog,U+md(vlog,U/3+md(vlog,U/5+md(vlog,U/7))))-du(L,p));
        I extra=md(p,md(tlog,tlog))/214;
        I candidate=max<I>(tail,extra);
        I limit=mu(xp,R+mu(U+du(U,qlow),du(mu(L,del+L),qlow-L)+candidate));
        if(limit<=dcut && xp>=massfloor){massfloor=xp;tail=candidate;break;}
    }
    I base=md(price,massfloor), lm=md(base,U+dd(U,qhi));
     I rhs=md(base,r+md(U+dd(U,qhi),tail))-error+max<I>(0,l-logone(l));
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
        I value=optimize(beta,du(mu(c,h),U+md(qhi,dd(a,P+a))),P,cap,lam);
        I slope=du(mu(max<I>(0,mu(P,K)-l-box_mass),U+R),p);
        I spare=max<I>(0,box_w-slope);
        slope-=md(dd(min(a,box_x),P),max<I>(0,box_w-slope));
        if(top<box_x && del+top>0){
            I cost=dd(md(box_x-top,box_x+top),2*mu(P,P));
            I save=md(md(spare,max<I>(0,dd(p,U+R)-top)),dd(cost,U+cost));
            slope-=dd(save,del+top);
        }
        value=min(value,mu(cap,max<I>(0,slope-dd(lam,P))));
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
    
    box_mass=low_mass; box_x=box_w=0;

    if(L<=U){
        const I B=5075*U/1000;
        I s=max(u.Slo*U,U+md(p,U+k)), S=min(u.Shi*U,U+mu(P,U+K));
        I h0=dd(U+r,P+U+r), h1=du(U+R,p+U+R);
        I y0=dd(max<I>(0,U-mu(U+L,h1)),P);
        I c1=du(S+B-U,p+U+l), cq=md(s+4037000000,h0);
        c1=min(c1,max(du(B+mu(p,U+K),p+U+l),du(B+mu(P,U+K),P+U+l)));
        cq=max(cq,min(md(5037000000+md(p,U+k),dd(U+r,p+U+r)),md(5037000000+md(P,U+k),dd(U+r,P+U+r))));
        c1=min(c1,du(mu(S+B-U,U-h0),p+l));
        I E0=mu(P,K)-l-low_mass;
        if(E0<=0)return true;
        I x0=0;
        for(int it=0;it<6;++it){
            x0=dd(md(md(cq,U+low_mass),md(U+x0,U+x0)),mu(B-U,E0));
            if(x0>L)return true;
        }
        if(p+l>x0)c1=min(c1,du(mu(S+B-U,max<I>(0,U-md(U+x0,h0))),p+l-x0));
        I R0=md(cq,U+dd(dd(l,P+l),U+L));
        if(R0>=B)return true;
        if(c1<=U||cq>=B)return true;
        I debit=max<I>(0,md(p,k)-L-du(S+B-U,B));
        I lg=logone(c1-U);
        I haz=lg-md(lg,lg)/218+cu(mu(mu(lg,lg),lg),71286);
        I budget=haz-dd(debit,P);
        I rat=dd(U+dd(4037000000,S),B), vv=dd(rat,2*U-rat);
        I j=2*md(vv,U+md(vv,vv)/3+md(md(vv,vv),md(vv,vv))/5+md(md(md(vv,vv),md(vv,vv)),md(vv,vv))/7);
        j+=md(j,j)/218;
        I lam=md(dd(4037000000,B),dd(l,U+l));
        I unused=max<I>(0,md(p,k)-L-du(S+B-U,B));
        I frac=dd(unused,S);
        I rawScore=j, alphaMin=lam;
        if(lam>=100000000 && s>=24*U && rat>=220000000){
            I vlow=U-du(max<I>(0,mu(P,K)-l),s);
            constexpr I choices[][2]={{68,5},{66,7},{65,7},{64,8},{62,10},{60,13},{58,16},{56,16},{54,16},{52,16},{50,16}};
            for(auto &row:choices){
                if(frac>row[1]*10000000)continue;
                I target=row[0]*10000000;
                I trial=j+md(dd(target,U-target),md(md(frac,frac),1550000000))/2;
                if(vlow<=0||trial>=budget)continue;
                I low=lam;
                for(I high=110000000;high<=target;high+=10000000){
                    if(high<=low)continue;
                    I length=du(U,md(s,U-du(mu(high,B),4037000000)));
                    I diff=max<I>(0,U-du(trial,budget)-du(length,vlow));
                    if(dd(md(diff,diff),length)<mu(du(mu(frac,1550000000),U-target),du(target-low,low)))break;
                    low=high;
                }
                if(low==target){lam=target;break;}
            }
        }
        j+=md(dd(lam,U-lam),md(md(frac,frac),(lam>=500000000?1550000000:U)))/2;
        if(budget<=j)return true;
        I mass=dd(R0+md(B,dd(md(budget,j),budget-j)),B-R0);
        I E=mu(P,K)-l-mass;
        if(E<=0)return true;
        I z=md(y0,max<I>(0,md(p,k)-L)), t=haz;
        I rawJ=max<I>(0,md(p,k)-L);
        if(rawJ>=S)return true;
        I v=max(dd(z,2*U+z),dd(rawJ,2*S-rawJ)), j0=2*md(v,U+md(v,v)/3+md(md(v,v),md(v,v))/5+md(md(md(v,v),md(v,v)),md(v,v))/7);
        j0+=md(j0,j0)/218;
        if(t<=j0)return true;
        I w=dd(md(t,j0),t-j0);
        I bonus=max<I>(0,U-du(mu(B-U,max<I>(0,mu(P,K)-l-w-U)),s));
        I rho=du(mu(E,h1),U-h1);
        I slack=max<I>(0,t-dd(max<I>(0,md(p,k)-L),P));
        I den=mu(mu(B,rho),slack)+mu(bonus,du(S,p));
        if(bonus&&den<=bonus)return true;
        if(bonus)bonus+=dd(md(bonus,bonus),den-bonus);
        I jlive=max<I>(0,md(p,k)-L);
        I rp=cq+md(R0-cq,dd(jlive,U+L+jlive));
        mass=max(mass,dd(rp+md(B,dd(md(budget,j),budget-j))+bonus,B-rp));
        if(s>=26*U && B<=5100000000 && alphaMin>=150000000 && rat>=220000000 && mu(P,K)-l<=md(s,330000000)){
            I fjoint=min<I>(frac,70000000);
            I trialJ=rawScore+md(dd(500000000,U-500000000),md(md(fjoint,fjoint),1550000000))/2;
            I mix=(336*trialJ+564*j0)/100-4*haz;
            if(mix>0)mass=max(mass,dd(rp+md(B,mix)+bonus,B-rp));
        }
        if(s>=27*U && B<=5100000000 && alphaMin>=150000000 && rat>=220000000 && mu(P,K)-l<=md(s,320000000)){
            I fjoint=min<I>(frac,70000000);
            I trialJ=rawScore+md(dd(550000000,U-550000000),md(md(fjoint,fjoint),1550000000))/2;
            I mix=(332*trialJ+568*j0)/100-4*haz;
            if(mix>0)mass=max(mass,dd(rp+md(B,mix)+bonus,B-rp));
        }
        if(s>=28*U && B<=5100000000 && alphaMin>=150000000 && rat>=220000000 && mu(P,K)-l<=md(s,300000000)){
            I fjoint=min<I>(frac,70000000);
            I trialJ=rawScore+md(dd(600000000,U-600000000),md(md(fjoint,fjoint),1550000000))/2;
            I mix=(328*trialJ+572*j0)/100-4*haz;
            if(mix>0)mass=max(mass,dd(rp+md(B,mix)+bonus,B-rp));
        }
        
        if(U+p+l>=15600000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(570000000,U-570000000),md(md(fj,fj),1550000000))/2;
            I net=5248*tj+9152*j0-6400*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        if(U+p+l>=17420000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(620000000,U-620000000),md(md(fj,fj),1550000000))/2;
            I net=5184*tj+9216*j0-6400*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        if(U+p+l>=17420000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(570000000,U-570000000),md(md(fj,fj),1550000000))/2;
            I net=5704*tj+11196*j0-8100*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        if(U+p+l>=19320000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(640000000,U-640000000),md(md(fj,fj),1550000000))/2;
            I net=5408*tj+10217*j0-7225*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        if(U+p+l>=19320000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(620000000,U-620000000),md(md(fj,fj),1550000000))/2;
            I net=5632*tj+11268*j0-8100*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        if(U+p+l>=21000000000 && B<=5100000000 && alphaMin>=200000000 && rat>=220000000){
            I fj=min<I>(frac,70000000);
            I tj=rawScore+md(dd(640000000,U-640000000),md(md(fj,fj),1550000000))/2;
            I net=5632*tj+11268*j0-8100*haz;
            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));
        }
        E=mu(P,K)-l-mass;
        if(E<=0)return true;
        if(p>mu(L,U+R)){
            I alpha=du(mu(R,p+L)+L,p-mu(L,U+R));
            w=max(w,mass-mu(alpha,E));
        }
        I x=0, lhs=md(cq,U+mass);
        for(int ix=0;ix<10;++ix){
            if(lhs>mu(B-U,E))return true;
            x=dd(md(lhs,md(U+x,U+x)),mu(B-U,E));
            if(x>L)return true;
            E=mu(P,K)-l-mass-md(x,w);
            if(E<=0)return true;
        }
        box_mass=max(low_mass,mass); box_x=x; box_w=w; I slope=min<I>(U/24,dd(U-L,mu(U+L,P)));
        I saving=md(8*U+x-L,E)-16*mass;
        if(saving>0){
            I pivot=4*L/5;
            I intercept=2*mu(pivot,pivot)+mu(L,U-pivot);
            I rate=min(intercept/24,dd(md(L,U-pivot),P));
            I upper=mu(intercept,E)-md(rate,saving);
            if(md(lhs,md(md(U+pivot,U+pivot),U+pivot))>mu(B-U,upper))return true;
        }
        if(saving>0)E-=md(slope,saving);
        if(md(md(cq,U+mass),md(U+L,U+L))>mu(mu(B-U,E),L))return true;
    }
    if(false && beta<U){
        if(mu(mu(beta,P),L)<md(base,expk))return true;
        if(mu(mu(mu(beta,P),R),U+L)<md(U-beta,l)/2)return true;
        if(!u.error&&mu(mu(beta,P),L)<md(u.price,expk))return true;
    }
    I widths[]={mu(du(P-p,p),14*U/10),du(K-k,k),du(R-r,U/20+r),mu(du(L-l,U/4+l),12*U/10)};
    int j=int(max_element(widths,widths+4)-widths);
    I spread=widths[j];
    int N=spread>15*U/100?4:spread>55*U/1000?8:spread>22*U/1000?16:spread>7*U/1000?32:64;
    I price=u.price,error=u.error;
    I optional_error=u.error;
    if(u.Shi==30 && 8*md(p,U+k)>=225*U)optional_error=93110000;
    if(u.Shi==30 && 8*md(p,U+k)>=226*U)optional_error=92200000;
    if(u.Shi==30 && 8*md(p,U+k)>=227*U)optional_error=91240000;
    if(u.Shi==30 && 8*md(p,U+k)>=228*U)optional_error=90230000;
    if(u.Shi==30 && 8*md(p,U+k)>=229*U)optional_error=89160000;
    if(u.Shi==30 && 8*md(p,U+k)>=230*U)optional_error=88050000;
    if(u.Shi==30 && 8*md(p,U+k)>=231*U)optional_error=86890000;
    if(u.Shi==32 && 4*md(p,U+k)>=118*U)error=80870000;
    if(u.Shi==32 && 4*md(p,U+k)>=120*U)error=76090000;
    if(u.Shi==32 && 4*md(p,U+k)>=121*U)error=72730000;
    if(u.Shi==32 && 4*md(p,U+k)>=122*U)error=69180000;
    if(u.Shi==32 && 4*md(p,U+k)>=123*U)error=65430000;
    if(u.Shi==36 && 4*md(p,U+k)>=125*U)error=61470000;
    if(u.Shi==36 && 4*md(p,U+k)>=126*U)error=57170000;
    if(u.Shi==36 && 4*md(p,U+k)>=127*U)error=52690000;
    if(u.Shi==36 && 4*md(p,U+k)>=128*U)error=48030000;
    if(u.Shi==36 && 4*md(p,U+k)>=130*U)error=38190000;
    if(u.Shi==36 && 4*md(p,U+k)>=132*U)error=27640000;
    if(u.Slo>=24&&u.Slo<30){
        I G=md(p,k)+4037000000;
        I price2=dd(dd(U+p,min(u.Shi*U,U+mu(P,U+K))+A)+md(dd(max(u.Slo*U,U+md(p,U+k)),max(u.Slo*U,U+md(p,U+k))+A),dd(md(G,G),mu(A,U+P))),A);
        I span=dd(md(4037000000,U+p),4037000000+mu(P,K));
        I length=min(l,max<I>(0,span-U));
        if(length){
            I area=max<I>(0,dd(2*length,2*U+length)-du(2*length,span)+dd(length+md(length,length)/2,mu(span,span)));
            price2+=dd(md(max(u.Slo*U,U+md(p,U+k)),area),mu(A,P+length));
        }
        price=max<I>(base+40000000,min<I>(85*U/100,price2));
        I jlo=max<I>(0,md(p,k)-L);
        I gain=md(el(k),r+md(U+dd(U,P),dd(md(jlo,jlo)+109*md(max(box_x,133000000+0*box_x),max(box_x,133000000+0*box_x)),218*P)));
        I floorX=U+dd(md(P,k)+4037000000-37000000,U+P);
        I ratioX=dd(floorX-U,floorX+U);
        I sqX=md(ratioX,ratioX);
        I logX=2*md(ratioX,U+md(sqX,U/3+md(sqX,U/5+md(sqX,U/7))));
        I tailX=max<I>(0,logX-du(L,p));
        I dropX=md(md(p,md(tailX,tailX))/214,U+dd(2*tailX,321*U));
        I firstX=max<I>(box_x,133000000);
        I initialX=md(dd(md(firstX,firstX),2*P),U+dd(2*firstX,3*P));
        I creditX=md(floorX,r+md(U+dd(U,P),initialX+dropX));
        gain=max(gain,creditX);
        I gtop=min<I>(11*U,mu(P,K)), logtop=logone(gtop);
        I factor=max<I>(price,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max<I>(p,12*U))+101750000,4037*U/1000));
        error=mu(du(min(u.Shi*U,U+mu(P,U+K)),md(4037*U/1000,4074*U/1000))+factor,37000000)-md(factor-price,min<I>(37000000,gain));
    } else if(u.Slo<30){price=base;error=r>=29300000?95000000:u.Slo>=20?97000000:158000000;}
    if(integral(b,beta,price,error,N))return true;
    if(u.Slo>=20&&u.Slo<30&&integral(b,beta,u.price,optional_error,N))return true;
    if(dep>=68||spread<100){
        if(integral(b,beta,price,error,2048)||(u.Slo>=20&&u.Slo<30&&integral(b,beta,u.price,optional_error,2048)))return true;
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
    for(auto u:bands){u.price=(u.Shi==29?71*U/100:u.Shi==30?84*U/100:u.Shi==32?87*U/100:u.Shi==36?91*U/100:u.price);u.error+=(u.Shi==24?5457:u.Shi==29?7112:u.Shi==30?8396:u.Shi==32?8595:u.Shi==36?6560:u.Shi==42?3473:0)*(U/100000);low_mass=u.Slo>=24&&u.Slo<30?142*U/100:12*U/10;
        nbox=ncell=depth=0;
        bool ok=prove({8*U/10,43*U,24*U/100,163*U/100,0,41*U/10,(u.Shi==20?460:u.Shi==24?320:u.Shi==29?229:u.Shi==30?215:u.Shi==32?195:u.Shi==36?162:u.Shi==42?86:u.Shi==48?74:66)*U/1000,20*U},u);
        printf("[%lld,%lld] %s  boxes %lld  cells %lld  depth %d\n",(long long)u.Slo,(long long)u.Shi,ok?"PASS":"FAIL",nbox,ncell,depth);
        fflush(stdout);success&=ok;
    }
    if(success)puts("PASS: all nine startup bands");
    return !success;
}
