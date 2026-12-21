// Exact first-tilt stationarity exclusion r < (3/20) A^2.
#include <array>
#include <iostream>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
using Int=__int128;
using U=std::int64_t;
constexpr U S=U(1)<<42;
U widen(Int x){if(x>INT64_MAX||x<INT64_MIN)throw std::overflow_error("int64"); return U(x);}
U dn(Int x,Int d=S){if(d<=0)throw std::domain_error("denominator");return widen(x>=0?x/d:(x+1)/d-1);}
U up(Int x,Int d=S){if(d<=0)throw std::domain_error("denominator");return widen(x<=0?x/d:(x-1)/d+1);}
struct I{U a,b;
 I():a(0),b(0){}
 explicit I(U x):a(widen(Int(x)*S)),b(a){}
 I(U a,U b):a(a),b(b){if(a>b)throw std::domain_error("bad interval");}
 static I q(U a,U b){return I(dn(Int(S)*a,b),up(Int(S)*a,b));}
};
I operator+(I a,I b){return I(widen(Int(a.a)+b.a),widen(Int(a.b)+b.b));}
I operator-(I a){return I(widen(-Int(a.b)),widen(-Int(a.a)));}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){std::array<Int,4>x{Int(a.a)*b.a,Int(a.a)*b.b,Int(a.b)*b.a,Int(a.b)*b.b};
 auto be=std::minmax_element(x.begin(),x.end());return I(dn(*be.first),up(*be.second));}
I inv(I x){if(x.a<=0)throw std::domain_error("positive denominator unresolved");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I minimum(I x,I y){return I(std::min(x.a,y.a),std::min(x.b,y.b));}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL);

#include <vector>

I powI(I a,int n){I x(1);for(int i=0;i<n;i++)x=x*a;return x;}
const I A_0=I::q(177,512),A_1=I::q(403,512),R_0=I::q(19,1000),R_1=I::q(15,64);
I width(I a){return point(widen(Int(a.b)-a.a));}

using Box4=std::array<I,4>; // A,r,V,w u/A
struct Counts {
 long n=0, ok=0, split=0, mask=0, act=0, residual=0, first=0;
 int d=0;
};
const I AbarLo=I::q(9,25),AbarHi=I::q(79,100),RbarLo=I::q(1,50),RbarHi=I::q(113,500);
I reciprocal_moment(I a,I v,U m) {
    I base=one-a/I(m);
    return (one+v/two+v*v/I(8))/powI(base,m);
}
I root_lo(I A,I r,I ss) {
    I a=lo(A),rhi=hi(r),H(0);
    for(int j=0;j<4;j++)H=H+a/(rhi+a*I::q(2*j+1,8))/I(4);
    return H+lo(ss)/(two*powI(rhi+hi(A),2));
}
I gain_hi(I A,I r,I ss) {
    I a=hi(A),rlo=lo(r),m[5];
    for(int j=0;j<5;j++){I p=a*I::q(j,4);m[j]=p*p/(rlo+p);}
    I trapezoid=a+I::q(3,7)*a*(m[0]+two*m[1]+two*m[2]+two*m[3]+m[4])/I(8);
    return minimum(hi(trapezoid),hi(a+(a*a-lo(ss))/I(4)));
}
bool possible(Box4 z,Counts& N) {
    auto [A,r,V,w]=z;
    I u=A*w,L=A*(one-w),R=r+u;
    I ss=A*A/I(8)+V,Ps=ss-u*u,Vs=Ps-L*L/I(7);
    if(Vs.b<0 || (V-A*A/I(4)).a>0) {N.mask++;return false;}
    I Ql=maximum(reciprocal_moment(L,pos(Vs),7),
                 reciprocal_moment(A,V,8)*(one-u));
    I P=Ql/(one-u),C=(one+r)*P,d=(one+r)*(P-one)-A;
    if((d-K*r).a>0){N.act++;return false;}
    I ghi=gain_hi(A,r,ss);
    I hh=root_lo(A,r,ss)+pos(ghi-hi(A))/(hi(r)+hi(A));
    if((C+pos(d)*hh-K*ghi).a>0){N.residual++;return false;}
    I Hs=root_lo(L,R,maximum(Ps,L*L/I(7)));
    I H=Hs+u/r,J=one+pos(L-R*Hs);
    I G=(R*Ql/powI(one-u,2))*(one+H)+pos(d)*R/powI(r,2)-K*J;
    if(G.a>0){N.first++;return false;}
    return true;
}
void prove(Box4 initial) {
    std::vector<std::pair<Box4,int>> todo={{initial,0}};Counts N;
    while(!todo.empty()){
      auto [x,d]=todo.back();todo.pop_back();++N.n;
      if(!possible(x,N))continue;
      bool done=false;
      done=(x[1]-I::q(3,20)*x[0]*x[0]).a>=0;
      if(done){++N.ok;continue;}
      if(N.split>100000||d>=40){
        std::cout<<"UNRESOLVED "<<"nodes "<<N.n<<" splits "<<N.split<<" depth "<<d<<"\n";
        for(auto q:x)std::cout<<double(q.a)/S<<".."<<double(q.b)/S<<" ";std::cout<<"\n";
        throw std::runtime_error("required complete cover");
      }
      const std::array<long,4> weight={1,2,3,3};
      int j=0;for(int i=1;i<4;i++)if(width(x[i]).a*weight[i]>width(x[j]).a*weight[j])j=i;
      U l=x[j].a,u=x[j].b,m=widen((Int(l)+u)/2);auto y=x;
      if(!(l<m&&m<u))throw std::runtime_error("mesh");
      x[j]=I(l,m);y[j]=I(m,u);
      todo.push_back({x,d+1});todo.push_back({y,d+1});
      ++N.split;N.d=std::max(N.d,d);
    }
    if(N.ok+N.mask+N.act+N.residual+N.first!=N.split+1)throw std::runtime_error("coverage accounting");
    if(N.mask!=53||N.act!=2686||N.residual!=137||N.first!=2050||N.ok!=1231||N.split!=6156||N.d!=28)throw std::runtime_error("deterministic counts");
    std::cout<<"PASS first stationary moment counts "<<N.mask<<","<<N.act<<","<<N.residual<<","<<N.first<<","<<N.ok<<","<<N.split<<","<<N.d<<std::endl;
}
int main() {
   const Box4 rect={I(AbarLo.a,AbarHi.b), I(RbarLo.a,RbarHi.b),I(0,I::q(13,200).b),I(I::q(1,50).a,I::q(1,8).b)};
   prove(rect);
}
