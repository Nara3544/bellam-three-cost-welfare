// Independent integer interval replay for middle-pair normalized prefix curvature.
// Bound on absolute intermediate sizes is enforced by checked signed 128-bit integer arithmetic.
#include <array>
#include <vector>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
using Int=__int128;
using U=std::int64_t;
constexpr U S=U(1)<<44;
static U narrowing(Int x){ if(x>INT64_MAX||x<INT64_MIN)throw std::overflow_error("narrowing"); return U(x); }
static U down(Int x, Int q=S){ if(q<=0)throw std::domain_error("divisor"); return narrowing(x>=0? x/q:(x+1)/q-1); }
static U up(Int x, Int q=S){ if(q<=0)throw std::domain_error("divisor"); return narrowing(x<=0? x/q:(x-1)/q+1); }
struct I {U a,b;
    I():a(0),b(0){}
    explicit I(U a):a(narrowing(Int(a)*S)),b(narrowing(Int(a)*S)){}
    I(U a,U b):a(a),b(b){if(a>b)throw std::domain_error("swapped endpoints");}
    static I q(U a,U b){return I(down(Int(S)*a,b),up(Int(S)*a,b));}
};
I operator+(I x,I y){return I(narrowing(Int(x.a)+y.a),narrowing(Int(x.b)+y.b));}
I operator-(I x){return I(narrowing(-Int(x.b)),narrowing(-Int(x.a)));}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
    if(x.a>=0&&y.a>=0)return I(down(Int(x.a)*y.a),up(Int(x.b)*y.b));
    std::array<Int,4> p{Int(x.a)*y.a,Int(x.a)*y.b,Int(x.b)*y.a,Int(x.b)*y.b};
    auto minmax=std::minmax_element(p.begin(),p.end());
    return I(down(*minmax.first),up(*minmax.second));
}
I inv(I x){if(x.a<=0)throw std::domain_error("inverse"); return I(down(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I pos(I x){return I(std::max(U(0),x.a),std::max(U(0),x.b));}
const I ONE(1), ZERO;
using A=std::array<I,4>;
using P=std::array<I,4>;
using B=std::array<I,6>;
P n(const A& a,const std::array<I,5>& ps,const int k,const I s,const I r,const I delta){
    const I Q=r+ps[k]+s, iq=inv(Q);
    if(k==0){I z=delta*iq;return P{ONE-z,z,-z,z};}
    I z=delta*iq;
    P C{ZERO,ZERO,ZERO,ZERO};
    I h=ONE;
    for(int i=k-1;i>=0;--i){
        I h1=a[i]*h,arg=h1*(ONE-s),g=a[i]*pos(ONE-h*(ONE-s));
        I slope=(Q*h1)/(r+ps[i]+arg);
        P child=n(a,ps,i,arg,r,delta);
        I power=ONE,gh=g*iq;
        for(int j=0;j<4;++j){
            C[j]=C[j]+gh*power*child[j];
            if(j<3)C[j+1]=C[j+1]+h1*power*child[j];
            power=power*(-slope);
        }
        h=h*(ONE-a[i]);
    }
    for(int j=1;j<4;++j)C[j]=C[j]-C[j-1];
    C[0]=C[0]+ONE-z;C[1]=C[1]+z;C[2]=C[2]-z;C[3]=C[3]+z;
    return C;
}
const I K=I::q(44814591370690667LL,10000000000000000LL);
const U AMAX=up(Int(S)*79,100);
struct stats {U mask=0,act=0,tiny=0,good=0,split=0;int maxdepth=0;};
static I point(U v){return I(v,v);}

bool tiny(const A& a,const I s){
    const U L=down(Int(S),1000);
    return a[3].b<=L && s.b<=L;
}
void visit(B b,int depth,stats& R){
    if(depth>R.maxdepth)R.maxdepth=depth;
    // Close the box under known sorted prefix and sum a_i+s <= AMAX.
    const I r=b[4];
    std::array<U,5> lo{b[0].a,b[1].a,b[2].a,b[3].a,b[5].a}, hi{b[0].b,b[1].b,b[2].b,b[3].b,b[5].b};
    for(int i=1;i<4;++i)lo[i]=std::max(lo[i],lo[i-1]);
    U total=lo[0]+lo[1]+lo[2]+lo[3]+lo[4];
    if(total>AMAX){++R.mask;return;}
    for(int i=0;i<5;++i)hi[i]=std::min(hi[i],AMAX-total+lo[i]);
    for(int i=2;i>=0;--i)hi[i]=std::min(hi[i],hi[i+1]);
    for(int i=0;i<5;++i){if(lo[i]>hi[i]){++R.mask;return;}}
    A a{I(lo[0],hi[0]),I(lo[1],hi[1]),I(lo[2],hi[2]),I(lo[3],hi[3])};
    I s(lo[4],hi[4]);
    std::array<I,5> ps{ZERO,a[0],a[0]+a[1],a[0]+a[1]+a[2],a[0]+a[1]+a[2]+a[3]};
    I q0=ONE-point(lo[4]);
    for(int i=0;i<4;++i)q0=q0*(ONE-point(lo[i]));
    U c0=(inv(q0)-ONE).a;
    auto activation_lhs=[&](U rv){return ((Int(S)+rv)*c0-Int(total)*S)-Int(rv)*K.b;};
    if(std::min(activation_lhs(r.a),activation_lhs(r.b))>0){++R.act;return;}
    U dl0=((ONE+point(r.a))*point(c0)-point(total)).a;
    U loD=pos(point(dl0)/K).a;
    if(tiny(a,s)){++R.tiny;return;}
    if(loD>r.b){++R.act;return;}
    try { if(n(a,ps,4,s,r,point(loD))[3].a>=0&&n(a,ps,4,s,r,point(r.b))[3].a>=0){++R.good;return;} }
    catch(const std::overflow_error&) { /* view this as an inconclusive enclosure and subdivide */ }
    if(depth>=70||R.split>=2000000){
        std::cout<<"BAD depth "<<depth<<" split "<<R.split<<" D "<<double(loD)/S<<" max "<<double(r.b)/S<<std::endl;
        for(I x:{a[0],a[1],a[2],a[3],r,s})std::cout<<double(x.a)/S<<" "<<double(x.b)/S<<std::endl;
        auto dl=n(a,ps,4,s,r,point(loD))[3]; auto dr=n(a,ps,4,s,r,point(r.b))[3];
        std::cout<<"range "<<double(dl.a)/S<<" "<<double(dl.b)/S<<" other "<<double(dr.a)/S<<" "<<double(dr.b)/S<<std::endl;
        throw std::runtime_error("unresolved interval");
    }
    b=B{a[0],a[1],a[2],a[3],r,s};
    const std::array<U,6> w{10,10,10,10,20,7};
    int i=0;
    for(int j=1;j<6;++j)if((b[j].b-b[j].a)*w[j]>(b[i].b-b[i].a)*w[i])i=j;
    U l=b[i].a,h=b[i].b,m=l+(h-l)/2;
    if(m==l||m==h)throw std::runtime_error("box resolution exhausted");
    ++R.split;
    if(R.split%50000==0)std::cout<<"splits "<<R.split<<std::endl;
    b[i]=I(m,h);visit(b,depth+1,R);
    b[i]=I(l,m);visit(b,depth+1,R);
}
int main(){
    const I a(0,I::q(3,10).b);
    stats R; B box{a,a,a,a,I(I::q(1,50).a,I::q(113,500).b),I(0,I::q(51,100).b)};
    // A_MAX is rounded upward on the dyadic grid.

    visit(box,0,R);
    if(R.mask+R.act+R.tiny+R.good!=R.split+1)throw std::runtime_error("box accounting");
    if(R.mask!=65||R.act!=5033||R.tiny!=512||R.good!=64299||R.split!=69908||R.maxdepth!=58)throw std::runtime_error("unexpected deterministic counts");
    std::cout<<"PASS domain "<<R.mask<<" activation "<<R.act<<" tiny "<<R.tiny<<" positive "<<R.good<<" splits "<<R.split<<" max depth "<<R.maxdepth<<std::endl;
}
