// Exact first-hazard exclusion using tilted insertion convexity and outward dyadic arithmetic.
// GCC 12+ or Clang with __int128 supported.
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
I inv(I x){return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I minimum(I x,I y){return I(std::min(x.a,y.a),std::min(x.b,y.b));}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I zero(0),one(1),two(2),K=I::q(204903,45097),K7=I::q(231,50);
I prob_lo(I A,int m){return lo(inv(pow(one-lo(A)/I(m),m)));}
I Hroot_lo(I a,I R,int m){
 const I A=lo(a),r=hi(R);
 I z;const int n=8;
 for(int i=0;i<n;++i)z=z+inv(r+A*I::q(2*i+1,2*n));
 return lo(A*z/I(n)+ A*A/(I(2*m)*pow(r+hi(a),2)));
}


// exact local Taylor in x=first hazard, y=top split (through the usual H recurrence)
struct D {I v,x,y,xy; D():v(),x(),y(),xy(){} D(I a):v(a),x(),y(),xy(){} D(I v,I x,I y,I xy):v(v),x(x),y(y),xy(xy){} };
D operator+(D a,D b){return D(a.v+b.v,a.x+b.x,a.y+b.y,a.xy+b.xy);}
D operator-(D a){return D(-a.v,-a.x,-a.y,-a.xy);}
D operator-(D a,D b){return a+(-b);}
D operator*(D a,D b){return D(a.v*b.v,a.x*b.v+a.v*b.x,a.y*b.v+a.v*b.y,a.xy*b.v+a.x*b.y+a.y*b.x+a.v*b.xy);}
D inv(D a){
 I iv=inv(a.v),q=iv*iv,c=q*iv;
 return D(iv,-q*a.x,-q*a.y,two*c*a.x*a.y-q*a.xy);
}
D operator/(D a,D b){return a*inv(b);}
using V=std::array<I,5>;
using S8=std::array<I,8>;
struct Stats{U mask=0,act=0,ok=0,split=0;int depth=0;};
const I minr=I::q(19,1000),maxr=I::q(15,64),minA=I::q(177,512),maxA=I::q(403,512); // all endpoints exact or outward
const I maxh=I::q(3,10),minu=I::q(177,20480),minb=I::q(177,3584);
D H(const std::array<D,5>& a,int j,D s,D radial){
    D den=radial+s;
    for(int i=0;i<j;++i)den=den+a[i];
    D N(one),p(one);
    for(int i=j-1;i>=0;--i){
       D p0=p*(D(one)-s), y=a[i]*p0,g=a[i]*(D(one)-p0);
       g.v=pos(g.v);
       N=N+g*H(a,i,y,radial);
       p=p*(D(one)-a[i]);
    }
    return N/den;
}
bool check(const S8& B){
    I u=B[0],m=B[5],v=B[6],r=B[7],p;
    for(int j=1;j<=4;++j)p=p+B[j];
    I L=p+m+v,A=L+u,R=r+u,e=R+p,x=R-u*L;
    if(x.a<=0)return false;
    // T = normalized residual at K; Q is the inverse middle-four survival.
    I Q(one);
    for(int j=1;j<=4;++j)Q=Q/(one-B[j]);
    I C=(one+r)*Q/((one-u)*(one-m)*(one-v));
    I d=pos(C-one-r-A);
    I Dh=minimum(K*r,d);
    I Cu=R*Q/(pow(one-u,2)*(one-m)*(one-v));
    I vm=(one-v)/(one-m),vm2=two*(one-v)/pow(one-m,2);
    I t=pos(one-vm);
    // First insertion lower slopes. Suffix H lower bound, and e=L-RH_suffix.
    I hlo=maximum(Hroot_lo(L,R,6),Hroot_lo(p,R,4)+m/e+v/(e+m));
    I Hlo=hlo+u/r, Ehi=pos(L-R*hlo);
    I Hulo=R/pow(r,2);
    I Fuu=two*Cu/(one-u)*(one+Hlo)+two*Cu*Hulo+two*d*R/pow(r,3);
    // h(0) and h(m) for five-hazard prefix with first hazard and R frozen.
    std::array<D,5> a;
    for(int j=0;j<5;++j)a[j]=D(B[j]);
    a[0].x=one;
    const D rr(r,-one,zero,zero);
    D h0=H(a,5,D(zero),rr), h=H(a,5,D(m,zero,one,zero),rr);
    const I Hm=h0.v-vm*h.v+v*h.y;
    const I Hum=h0.x-vm*h.x+v*h.xy;
    const I pG=(p+u+m)/(e+m);
    const I mm=vm2*(Hlo+K*pG)-two*t*pos(Hm);
    if(Fuu.a<=0||mm.a<=0)return false;
    // First insertion identity implies G_{um}=t-R ∂_mH_suffix.
    // Evaluate suffix h directly without first hazard and with fixed R.
    std::array<D,5> w;
    for(int j=0;j<4;++j)w[j]=D(B[j+1]);
    D s0=H(w,4,D(zero),D(R));
    D sm=H(w,4,D(m,zero,one,zero),D(R));
    const I radix=R/pow(r,2);
    // Isolate first-leaf term exactly from all other first-insertion derivatives.
    const I t0=pos(t);
    // Gux=t-R*H_suffix,m, hence leave its t term grouped with other losses.
    const I SuffixDerivative=s0.v-vm*sm.v+v*sm.y;
    I central=Cu*Hm+I(d.a,Dh.b)*Hum+K*R*SuffixDerivative-t0*(radix+K)-I(0,(t0*Ehi*R/pow(x,2)).b);
    I cross=point(std::max(widen(-Int(central.a)),central.b));
    return (Fuu*mm-cross*cross).a>0;
}
void solve(S8 a,int dep,Stats& S){
    if(dep>S.depth)S.depth=dep;
    I A;
    for(int j=1;j<=6;++j)a[j].a=std::max(a[j].a,a[j-1].a);
    for(int j=5;j>=0;--j)a[j].b=std::min(a[j].b,a[j+1].b);
    for(int j=0;j<7;++j){
      if(a[j].a>a[j].b){++S.mask;return;}
      A=A+a[j];
    }
    if(A.a>maxA.b||A.b<minA.a||(A-I(40)*a[0]).a>0){++S.mask;return;}
    I q(one);
    for(int j=0;j<7;++j)q=q*(one-a[j]);
    if(((one+a[7])*(inv(q)-one)-A-K*a[7]).a>0){++S.act;return;}
    try{if(check(a)){++S.ok;return;}}catch(const std::overflow_error&){}catch(const std::domain_error&){}
    if(dep>=70||S.split>=2200000){
      std::cout<<"OPEN split "<<S.split<<" depth "<<dep<<std::endl;
      for(auto x:a)std::cout<<double(x.a)/::S<<" "<<double(x.b)/::S<<std::endl;
      throw std::runtime_error("open");
    }
    int j=0;for(int k=1;k<8;++k)if(a[k].b-a[k].a>a[j].b-a[j].a)j=k;
    U l=a[j].a,h=a[j].b,m=l+(h-l)/2;
    ++S.split;if(S.split%50000==0)std::cout<<"running "<<S.mask<<" "<<S.act<<" "<<S.ok<<" "<<S.split<<std::endl;
    a[j]=I(m,h);solve(a,dep+1,S);a[j]=I(l,m);solve(a,dep+1,S);
}
int main(){
 S8 B;
 for(int j=0;j<7;++j)B[j]=I(minu.a,maxh.b);
 B[6].a=minb.a;B[7]=I(minr.a,maxr.b);
 Stats S;solve(B,0,S);
 if(S.mask+S.act+S.ok!=S.split+1)throw std::runtime_error("accounting");
 if(S.mask!=10462||S.act!=28567||S.ok!=319153||S.split!=358181||S.depth!=53)throw std::runtime_error("unexpected deterministic counts");
 std::cout<<"PASS "<<S.mask<<" "<<S.act<<" "<<S.ok<<" "<<S.split<<" depth "<<S.depth<<std::endl;
}
