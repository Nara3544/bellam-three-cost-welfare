// Exact sharper (5/2) top-pair quadratic separation at nine costs.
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

const I KL(4);
const I zero_global(0),cap=I::q(3,10);
using B=std::array<I,4>; // A,r,max top hazard v,u
struct Counts2 {long order=0, domain=0,n=0,tight=0,split=0;int dep=0;};
I sq(I x){return pos(x*x);}

I powerLower(I A,I ss) {
 I d0=(sq(A)+ss)/two+A*sq(A)/I(6)+A*ss/I(2)+A*sq(A)*A/I(24);
 return d0;
}
I slope_debit_up(I r,I u,I p,I D) {
 // A prefix input t∈[0,u] yields immediate child s=h_j(1−t).
 // Let z be the total of earlier hazards at that child. All lower ranks 
 // a_j≤u; h_j≤a_j. D-specific absolute and relative bounds below.
 I base(0),mu(0);
 // Partition the possible earlier cumulative prefix and selected hazard.
 // Each enclosure is an upper bound for h_j^2[2 n' + (g_j/Q_j)(2n'+M_j)] per a_j:
 // h_j^2/a_j≤a_j; g_j/a_j≤1−(1−u)(1−p+z+a_j)^+.
 // Keeping g with the child denominator makes root perturbation cheap.
 for(int j=0;j<4;j++)for(int k=0;k<4;k++){
   I P0=p*I::q(j,4),P1=p*I::q(j+1,4);
   I A0=u*I::q(k,4),A1=u*I::q(k+1,4);
   I hLow=A0*pos(one-p+P0+A0)*(one-u);
   I q=r+P0+hLow;
   I rG=maximum(zero_global, A1*pos(one-(one-u)*pos(one-p+P0+A0)))/q;
   I J=minimum(one+inv(r),(P1+D/q)/q);
   I oneTest=I(2)*A1*J*(one+rG);
   I muTest=A1*rG;
   base=maximum(base,oneTest);
   mu=maximum(mu,muTest);
 }
 mu=mu*p;
 if(mu.b>=S)throw std::domain_error("curvature contraction unresolved");
 return p*base/(one-mu);
}

bool cert(B z,Counts2& N,I Bhi){
 auto [A,r,v,u]=z;
 I p=pos(A-u-v);
 if(u.a>v.b || (I(6)*u-p).b<0 || (I(25)*p-I(3)*A).b<0 ||
    (r-I::q(3,20)*sq(A)).b<0 || (v-A/I(8)).b<0){N.order++;return true;}
 I e=r+p,Q=e+u;
 I ss=maximum(sq(A)/I(8),sq(u)+sq(v)+sq(p)/I(6));
 I d0=powerLower(A,ss), dFloor=d0+r*(A+d0);
 I pRec=inv((one-u)*(one-v)*powI(one-p/I(6),6));
 I delta=maximum(dFloor,pos((one+r)*(pRec-one)-A));
 if(delta.a>(K*r).b||(ss-I::q(3,8)*sq(A)).a>0||(ss-sq(A)/I(8)-I::q(13,200)).a>0){N.domain++;return true;}
 I Ghi=gain_hi(A,r,ss);
 I Hmin=root_lo(A,r,ss);
 I h0=Hmin+pos(Ghi-hi(A))/(hi(r)+hi(A));
 if((one+r+A+delta+delta*h0-K*Ghi).a>0){N.domain++;return true;}
 if((pos(v-u)-Bhi*sq(u)).b<0){N.n++;return true;}
 I N0=(p+u)/Q;
 I w0=(N0+Hmin/K)/(one-u);
 I pInv=inv((one-u)*(one-v)*(one-p));
 I Dhi=minimum(r,pos((one+r)*(pInv-one)-A)/KL);
 I M;
 try {M=slope_debit_up(r,u,p,Dhi);}catch(const std::domain_error&){return false;}
 I sz=(p+Dhi/Q)/Q;
 I capE1=maximum(M/(two*w0),(sz+M/two)/(sz+w0))/e;
 if(capE1.b<Bhi.a){N.tight++;return true;}
 if((pos(v-u)-capE1*sq(u)).a>0){N.tight++;return true;}
 return false;
}
int main() {
 const I hiT=I::q(5,2);
 B rect{I(AbarLo.a,AbarHi.b),I(RbarLo.a,RbarHi.b),I((AbarLo/I(8)).a,cap.b),
          I((AbarLo/I(50)).a,cap.b)};
 std::vector<std::pair<B,int>> todo{{rect,0}};Counts2 n;
 while(!todo.empty()){
  auto [x,d]=todo.back();todo.pop_back();
  if(cert(x,n,hiT))continue;
  if(n.split>4000000||d>=56){std::cout<<"UNRESOLVED "<<n.order<<","<<n.domain<<","<<n.n<<","<<n.tight<<","<<n.split<<","<<n.dep<<std::endl; for(auto z:x)std::cout<<double(z.a)/S<<","<<double(z.b)/S<<" ";std::cout<<std::endl;return 1;}
  const std::array<int,4>w={1,2,2,2};int j=0;
  for(int i=1;i<4;i++)if((x[i].b-x[i].a)*w[i]>(x[j].b-x[j].a)*w[j])j=i;
  U l=x[j].a,h=x[j].b,m=(l+h)/2;auto y=x;
  if(!(l<m&&m<h))throw std::runtime_error("mesh");
  x[j]=I(l,m);y[j]=I(m,h);
  todo.push_back({x,d+1});todo.push_back({y,d+1});
  n.split++;n.dep=std::max(n.dep,d);
 }
 if(n.order+n.domain+n.n+n.tight!=n.split+1)throw std::runtime_error("accounting");
 if(n.order!=229||n.domain!=1880590||n.n!=199773||n.tight!=1039208||n.split!=3119799||n.dep!=54)throw std::runtime_error("unexpected exact replay counts");
 std::cout<<"PASS "<<n.order<<","<<n.domain<<","<<n.n<<","<<n.tight<<","<<n.split<<","<<n.dep<<std::endl;
}
