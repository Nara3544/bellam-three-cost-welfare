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
const I zero(0),one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL),K8=I::q(204903,45097);
I prob_lo(I A,int m){return lo(inv(pow(one-lo(A)/I(m),m)));}
I gain_hi(I A,I R,int m){
 const I s=hi(A),r=lo(R);
 const int n=8;
 I T;
 for(int i=0;i<=n;++i){I p=s*I::q(i,n);T=T+(i==0||i==n?one:two)*p*p/(r+p);}
 T=s*T/I(2*n);
 return hi(minimum(s+I::q(m-1,4*m)*s*s,s+I::q(m-1,2*m)*T));
}
I Hroot_lo(I a,I R,int m){
 const I A=lo(a),r=hi(R);
 I z;const int n=8;
 for(int i=0;i<n;++i)z=z+inv(r+A*I::q(2*i+1,2*n));
 return lo(A*z/I(n)+ A*A/(I(2*m)*pow(r+hi(a),2)));
}
I prefix_prob_lo(I A,I w,int m){
 const I tlo=lo(A),whi=hi(w);
 const I p=lo(tlo*(one-whi));
 const I ulo=lo(tlo*whi);
 return lo(inv((one-ulo)*pow(one-p/I(m-1),m-1)));
}
struct Stats{U akt=0, value=0, face=0, splits=0;int depth=0;};
using B=std::array<I,3>;
void cover(B box,int depth,Stats& s){
 if(depth>s.depth)s.depth=depth;
 const I A=box[0],r=box[1],w=box[2],u=A*w;
 const I P8=prefix_prob_lo(A,w,8);
 const I g8=gain_hi(A,r,8);
 // d_8 < K r. Minimize affine fixed-P lower estimate at the r endpoints.
 const I d8lo=(one+lo(r))*(P8-one)-hi(A);
 const I a8a=d8lo-K*lo(r), a8b=(one+hi(r))*(P8-one)-hi(A)-K*hi(r);
 if(minimum(a8a,a8b).a>=0){++s.akt;return;}
 const I h8=Hroot_lo(A,r,8)+pos(g8-hi(A))/(hi(r)+hi(A));
 if(((one+lo(r))*P8+pos(d8lo)*h8-K*g8).a>=0){++s.value;return;}
 // Prefix formed by deleting first hazard while keeping R=r+u fixed.
 const I p=A*(one-w), R=r+u;
 const I P=prob_lo(p,7),d=pos((one+lo(R))*(P-one)-hi(p));
 const I g=gain_hi(p,R,7), h=Hroot_lo(p,R,7);
 const I e=pos(hi(p)-lo(R)*h); // e=J-1=p-RH0 exactly.
 // Since C, H0 and d0 are increasing in P and H0 and the boundary residual is
 // always ≥ (K8-K)G0, eliminate G0 and H0 jointly through their scalar envelopes.
 const I slope=pos(pos(K-lo(d/hi(R)))*(one+e)-lo(R)*P*(one+h));
 // First-hazard stationary tangent is bounded below by value at zero
 // plus lower slope times u and lower half second derivative times u².

 const I cur=lo(R)*P*(one+h)+P+lo(d/pow(hi(R),2));
 const I face1=(K8-K)*lo(p);
 const I flow=((one+lo(R))*P+lo(d)*(h+pos(g-hi(p))/(hi(R)+hi(p)))-K*g);
 // The actual first-deleted prefix is activated at the comparison K, as shown analytically.
 const I face2=flow;
 I bound=maximum(face1,face2)-hi(u)*hi(slope)+pow(lo(u),2)*lo(cur);

 // Stronger joint linear optimization: condition on G_0, rather than separately
 // combining the pessimistic low G_0 in the boundary margin and high G_0 in slope.
 // H_0 >= h and H_0 >= h+(G_0-p)/(R+p) using the nonroot flow identity.
 // G_0 <= g; split its entire legal interval into 16 closed subslabs.
 if(bound.a<=0) {
   U a0=p.a,b0=g.b,low_bound=INT64_MAX;
   const I c0=(one+lo(R))*P;
   for(int j=0;j<16;++j){
     U l=a0+dn(Int(b0-a0)*j,16),hstep=a0+up(Int(b0-a0)*(j+1),16);
     const I gl=point(l),gh=point(hstep);
     const I Hlo=h+pos(gl-hi(p))/(hi(R)+hi(p));
     const I el=pos(hi(p)-lo(R)*Hlo);
     const I sl=pos(pos(K-lo(d/hi(R)))*(one+el)-lo(R)*P*(one+Hlo));
     const I boundary=maximum((K8-K)*gl,c0+lo(d)*Hlo-K*gh);
     const I curvature=lo(R)*P*(one+Hlo)+P+lo(d/pow(hi(R),2));
     I candidate=boundary-hi(u)*hi(sl)+pow(lo(u),2)*lo(curvature);

     low_bound=std::min(low_bound,candidate.a);
     if(low_bound<=0)break;
   }
   if(low_bound>0)bound=point(low_bound);
 }
 if(bound.a>0){++s.face;return;}
 if(depth>=65||s.splits>=3000000){
   for(I a:box)std::cerr<<double(a.a)/S<<" "<<double(a.b)/S<<"\n";
   std::cerr<<"margin "<<double(bound.a)/S<<" depth "<<depth<<" splits "<<s.splits<<"\n";
   throw std::runtime_error("unresolved");
 }
 const std::array<U,3> weights{1,2,8};
 int j=0;for(int i=1;i<3;++i)if(weights[i]*(box[i].b-box[i].a)>weights[j]*(box[j].b-box[j].a))j=i;
 const U a=box[j].a,b=box[j].b,mid=a+(b-a)/2;
 if(!(a<mid&&mid<b))throw std::runtime_error("resolution");
 ++s.splits;
 box[j]=I(mid,b);cover(box,depth+1,s);
 box[j]=I(a,mid);cover(box,depth+1,s);
}
int main(){
 Stats s;
 B box{I(I::q(9,25).a,I::q(79,100).b),I(I::q(1,50).a,I::q(113,500).b),I(0,I::q(1,50).b)};
 cover(box,0,s);
 if(s.akt+s.value+s.face!=s.splits+1)throw std::runtime_error("bad cover");
 if(s.akt!=2||s.value!=363||s.face!=1081||s.splits!=1445||s.depth!=19)throw std::runtime_error("unexpected counts");
 std::cout<<"PASS activation "<<s.akt<<" scalar "<<s.value<<" face "<<s.face<<" splits "<<s.splits<<" depth "<<s.depth<<"\n";
}
