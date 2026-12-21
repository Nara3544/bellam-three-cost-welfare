// Exact refined top-hazard cuts for the true diagonal family.
// Requires GCC or Clang with __int128.
#include <array>
#include <iostream>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>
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
I inv(I x){if(x.a<=0)throw std::domain_error("nonpositive reciprocal");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
const I zero(0),one(1),two(2),K=I::q(45436146362329342LL,10000000000000000LL);

using P7=std::array<I,7>;

// M<0> is the basic interval arithmetic type when a point is used to pick
// a radial anchor. No point-search decisions are hypotheses of the proof.
template<int N> struct M {
 I c;std::array<I,N> d;
 M(I c=I(0)):c(c),d{}{}
};
template<int N> M<N> operator+(const M<N>&x,const M<N>&y){
 M<N> q(x.c+y.c);for(int j=0;j<N;++j)q.d[j]=x.d[j]+y.d[j];return q;
}
template<int N> M<N> operator-(const M<N>&x){
 M<N> q(-x.c);for(int j=0;j<N;++j)q.d[j]=-x.d[j];return q;
}

template<int N> M<N> operator-(const M<N>&x,const M<N>&y){return x+(-y);}
template<int N> M<N> operator*(const M<N>&x,const M<N>&y){
 M<N> q(x.c*y.c);for(int j=0;j<N;++j)q.d[j]=x.d[j]*y.c+x.c*y.d[j];return q;
}
template<int N> M<N> inv(const M<N>&x){
 I z=inv(x.c),z2=z*z; M<N> b(z);for(int j=0;j<N;++j)b.d[j]=-x.d[j]*z2;return b;
}
template<int N> M<N> operator/(const M<N>&x,const M<N>&y){return x*inv(y);}
template<int N> M<N> mp(M<N> x){x.c=pos(x.c);return x;}

template<class T> struct Pair{T G,H;};
template<class T> Pair<T> rec(const std::array<T,7>& a,int j,T t,T r,bool at_left=false){
   T p=t;for(int k=0;k<j;++k)p=p+a[k];
   T ir=inv(r+p),pr(one);
   Pair<T> z{T(one),ir};
   for(int k=j-1;k>=0;--k){
      if(at_left&&k==j-1){pr=pr*(T(one)-a[k]);continue;}
      T ell=pr*(T(one)-t),g=(k==j-1?mp(a[k]*t):mp(a[k]*(T(one)-ell)));
      T n=g*ir;
      auto child=rec(a,k,a[k]*ell,r);
      z.G=z.G+n*child.G;z.H=z.H+n*child.H;
      pr=pr*(T(one)-a[k]);
   }
   return z;
}
template<class T> T score(const std::array<T,7>&a,T r,T KK=T(K)){
 T A,Q(one),G,H;
 for(int j=0;j<7;++j){A=A+a[j];Q=Q*(T(one)-a[j]);}
 Q=inv(Q);
 for(int j=0;j<7;++j){
    auto u=rec(a,j,T(zero),r,true);
    G=G+a[j]*u.G;if(j)H=H+a[j]*u.H;
 }
 T C=(T(one)+r)*Q,d=(T(one)+r)*(Q-T(one))-A,
   leaf=a[0]*(Q-T(one)+(Q-T(one)-A)/r);
 return C+d*H-KK*G+leaf;
}

template<int N> struct P{
 // Outer symmetric quadratic polynomials; keep only coefficients through
 // T^2 and bind all other terms by absolute value on the normalized cube.
 I v,g;std::array<I,N> d;
 std::array<I,N*(N+1)/2> h;
 std::array<I,3> n;
 P(I v=I(0)):v(v),g(),d{},h{},n{}{n[0]=maximum(-v,v);}
 static I abs(I x){return maximum(x,-x);}
 void norms(){n={abs(v),I(0),I(0)};for(I x:d)n[1]=n[1]+abs(x);for(I x:h)n[2]=n[2]+abs(x);}
 static P var(I mid,I rad,int j){P x(mid);x.d[j]=rad;x.n[1]=abs(rad);return x;}
};

template<int N> P<N> operator+(const P<N>&a,const P<N>&b){
 P<N> c(a.v+b.v);c.g=hi(a.g+b.g);
 for(int j=0;j<N;++j)c.d[j]=a.d[j]+b.d[j];
 for(int j=0;j<N*(N+1)/2;++j)c.h[j]=a.h[j]+b.h[j];
 c.norms();return c;
}
template<int N> P<N> operator-(const P<N>&a){
 P<N> c(-a.v);c.g=a.g;
 for(int j=0;j<N;++j)c.d[j]=-a.d[j];
 for(int j=0;j<N*(N+1)/2;++j)c.h[j]=-a.h[j];
 c.n=a.n;return c;
}
template<int N> P<N> operator-(const P<N>&a,const P<N>&b){return a+(-b);}
template<int N> P<N> operator*(const P<N>&a,const P<N>&b){
 P<N> c(a.v*b.v);
 for(int j=0;j<N;++j)c.d[j]=a.d[j]*b.v+a.v*b.d[j];
 int k=0;for(int i=0;i<N;++i)for(int j=i;j<N;++j,++k){
  c.h[k]=a.h[k]*b.v+a.v*b.h[k]+a.d[i]*b.d[j];
  if(i!=j)c.h[k]=c.h[k]+a.d[j]*b.d[i];
 }
 I ae=a.n[0]+a.n[1]+a.n[2],be=b.n[0]+b.n[1]+b.n[2];
 c.g=hi(a.g*be+ae*b.g+a.g*b.g+a.n[2]*(b.n[1]+b.n[2])+a.n[1]*b.n[2]);
 c.norms();return c;
}
template<int N> P<N> inv(const P<N>&a) {
 I x=a.n[1]+a.n[2]+a.g;
 if(x.b>=a.v.a)throw std::domain_error("remainder pole");
 I q=inv(a.v),q2=q*q,q3=q2*q;
 P<N> b(q);for(int j=0;j<N;++j)b.d[j]=-q2*a.d[j];
 int k=0;for(int i=0;i<N;++i)for(int j=i;j<N;++j,++k) {
   b.h[k]=-q2*a.h[k]+I(i==j?1:2)*q3*a.d[i]*a.d[j];
 }

 // Ordinary reciprocal expansion around a.v. The local polynomial
 // independent-error term and all nonquadratic products stay on disk.
 const I f=a.n[2]+a.g;
 b.g=hi(q2*a.g+q3*f*(two*a.n[1]+f)+
        q3*x*x*x/(lo(a.v)-hi(x)));
 b.norms();return b;
}
template<int N> P<N> operator/(const P<N>&a,const P<N>&b){return a*inv(b);}

template<int N> P<N> mp(P<N> x){return x;}

template<int N> bool positive_poly(const P<N>& p,bool use_psd){
 I constant=lo(p.v)-p.g;
 I lin=p.n[1],hl=p.n[2];
 if((constant-lin-hl).a>0)return true;
 std::array<I,N> gg,curv{};
 std::array<std::array<I,N>,N> H{};
 int pad=0;for(int i=0;i<N;++i)for(int j=i;j<N;++j,++pad){
   if(i==j){curv[i]=lo(p.h[pad]);H[i][i]=two*p.h[pad];}
   else{H[i][j]=p.h[pad];H[j][i]=p.h[pad];}
 }
 for(int i=0;i<N;++i){
    for(int j=0;j<N;++j)if(i!=j)curv[i]=curv[i]-hi(maximum(-H[i][j],H[i][j]))/two;
    gg[i]=hi(maximum(-p.d[i],p.d[i]));
 }
 I db=constant;
 for(int i=0;i<N;++i){
   if(curv[i].a>0 && gg[i].b<(two*curv[i]).a)db=db-gg[i]*gg[i]/(I(4)*curv[i]);
   else db=db-gg[i]+curv[i];
 }
 if(db.a>0)return true;
 if(!use_psd) return false;
 // Enclose H by its dyadic midpoint and subtract off a row-sum diagonal
 // for interval error; handle gradient uncertainty similarly. Minimize the
 // safe positive definite second-order form on all of R^N.
 std::array<I,N> g=p.d;
 I v=constant;
 for(int i=0;i<N;++i){
   I corr;
   for(int j=0;j<N;++j){
    I x=H[i][j];U m=x.a+(x.b-x.a)/2;
    corr=corr+point(std::max(m-x.a,x.b-m));H[i][j]=point(m);
   }
   I x=g[i];U m=x.a+(x.b-x.a)/2;
   v=v-point(std::max(m-x.a,x.b-m));g[i]=point(m);
   H[i][i]=H[i][i]-corr;
 }
 for(int i=0;i<N;++i){
   I a=H[i][i];if(a.a<=0)return false;
   v=v-g[i]*g[i]/(two*a);
   if(v.b<=0)return false;
   for(int j=i+1;j<N;++j){
      I fac=H[j][i]/a;g[j]=g[j]-fac*g[i];
      for(int k=i+1;k<N;++k)H[j][k]=H[j][k]-fac*H[i][k];
   }
 }
 return v.a>0;
}

template <typename T> struct Dual{
 T c,d;
 Dual(T v=T(zero)):c(v),d(T(zero)){}
 Dual(T c_,T d_):c(c_),d(d_){}
};
template<class T> Dual<T> operator+(const Dual<T>&a,const Dual<T>&b){return Dual<T>(a.c+b.c,a.d+b.d);}
template<class T> Dual<T> operator-(const Dual<T>&a){return Dual<T>(-a.c,-a.d);}
template<class T> Dual<T> operator-(const Dual<T>&a,const Dual<T>&b){return a+(-b);}
template<class T> Dual<T> operator*(const Dual<T>&a,const Dual<T>&b){return Dual<T>(a.c*b.c,a.c*b.d+a.d*b.c);}
template<class T> Dual<T> inv(const Dual<T>&a){T q=inv(a.c);return Dual<T>(q,-q*q*a.d);}
template<class T> Dual<T> operator/(const Dual<T>&a,const Dual<T>&b){return a*inv(b);}
template<class T> Dual<T> mp(Dual<T> a){a.c=mp(a.c);return a;}
I absI(I x){return maximum(x,-x);}
I cx(I a){return point(a.a+(a.b-a.a)/2);}
I dx(I a){return point((a.b-a.a+1)/2);}
I Qlo(const P7& a){I q(one);for(I x:a)q=q*(one-lo(x));return lo(inv(q));}
I Qhi(const P7& a){I q(one);for(I x:a)q=q*(one-hi(x));return hi(inv(q));}
I simple_upper_cut(const P7& a){
 I L;for(I x:a)L=L+lo(x);
 I aq=Qhi(a);
 return hi((aq-one-L)/(aq-one));
}
I guess(const P7&a){
 std::array<Dual<M<0>>,7> b;
 for(int j=0;j<7;++j)b[j]=Dual<M<0>>(M<0>(cx(a[j])));
 U l=I::q(19,1000).a,h=I::q(15,64).b;
 for(int i=0;i<13;++i){
   U m=l+(h-l)/2;
   Dual<M<0>> a0(M<0>(point(m)),M<0>(one));
   if(score(b,a0).d.c.a>0)h=m;else l=m;
 }
 return point(l+(h-l)/2);
}
template<int N> bool check_tight_radius(const P7&a,I r0){
  std::array<Dual<P<N>>,7> b;
  for(int j=0;j<7;++j)b[j]=Dual<P<N>>(P<N>::var(cx(a[j]),dx(a[j]),j));
  Dual<P<N>> r{P<N>(r0),P<N>(one)};
  auto val=score(b,r);
  I LL=Qlo(a),t=simple_upper_cut(a);
  I B=absI(val.d.v)+val.d.n[1]+val.d.n[2]+val.d.g;
  if(B.b>=LL.a)return false;
  // Rather than debit max B^2 over the entire box, preserve curvature
  // by carrying its polynomial and divide by a certified shared scalar.
  I delta=hi((r0+t)/(I(4)*(LL-hi(B))));
  P<N> p=val.c-P<N>(delta)*(val.d*val.d);
  return positive_poly(p,true);
}


I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
I prob_lo(I A,int m){return lo(inv(pow(one-lo(A)/I(m),m)));}
I Hroot_lo(I a,I R,int m){
 const I A=lo(a),r=hi(R);
 I z;const int n=8;
 for(int i=0;i<n;++i)z=z+inv(r+A*I::q(2*i+1,2*n));
 return lo(A*z/I(n)+ A*A/(I(2*m)*pow(r+hi(a),2)));
}

I dlo(const I q,I A){
 const I rmin=I::q(19,1000),den=K+one-lo(q);
 if(den.a<=0)return lo(rmin); // This additional activation gate is optional.
 return maximum(lo(rmin),lo(pos(lo(q)-one-hi(A))/den));
}
I qlo7(const P7& a,I A){
 I r=Qlo(a),A0=lo(A),b=lo(a.back());
 I Q=prob_lo(A0,7);
 if(b.a>(hi(A)/I(7)).b && A.a>=b.a){
    I P=(one-b)*pow(one-(A0-b)/I(6),6);
    Q=maximum(Q,lo(inv(P)));
 }
 return maximum(r,Q);
}
I inv_rootH(const P7& a,I r) {
 I p,ans;
 for(int j=0;j<7;++j){ans=ans+a[j]/(r+p);p=p+a[j];}
 return ans;
}
bool cheap(const P7& a,I A,I Q,I rr){
  I g=hi(A),r=lo(rr),qa=lo(Q);
  I eps;for(int i=0;i<=4;++i){I p=g*I::q(i,4);eps=eps+I(i==0||i==4?1:2)*p*p/(r+p);}
  I gg=hi(g+I::q(5,96)*g*eps);
  I h=maximum(lo(inv_rootH(a,hi(rr))),Hroot_lo(A,rr,7));
  I d=pos(lo((one+r)*(qa-one)-g));
  return ((one+r)*qa+d*(h+(gg-g)/(hi(rr)+g))-K*gg).a>0;
}

template<int N> bool first_order(const P7& a,I q,I at){
  // Minimal exact first-order check before expensive second-order model.
  std::array<Dual<M<N>>,7> b,mid;
  for(int j=0;j<7;++j) {
    M<N> e(a[j]),g(cx(a[j]));e.d[j]=one;g.d[j]=one;
    b[j]=Dual<M<N>>(e);mid[j]=Dual<M<N>>(g);
  }
  Dual<M<N>> r{M<N>(at),M<N>(one)};
  auto val=score(b,r),c=score(mid,r);
  I B=c.d.c,F=c.c.c;
  for(int j=0;j<7;++j){
     I dif=a[j]-cx(a[j]);B=B+val.d.d[j]*dif;F=F+val.c.d[j]*dif;
  }
  I D0=lo(F),BB=hi(absI(B)),Z=lo(q),t=simple_upper_cut(a);
  return BB.b<Z.a && (D0-(at+t)*BB*BB/(I(4)*(Z-BB))).a>0;
}


I checked_posmax(I x){return maximum(x,I(0));}
using B7=P7;
const I RLO=I::q(19,1000),RHI=I::q(15,64),AMIN=I::q(177,512),AMAX=I::q(403,512);
const I KT=I::q(907,200),KC=I(KT.a,K.b);
I absrec(I x){return maximum(x,-x);}
struct PTerm{P<7> Q,A;};
PTerm transformed(const B7& a){
 P<7> A,Q(one);
 for(int j=0;j<7;j++){auto x=P<7>::var(cx(a[j]),dx(a[j]),j);A=A+x;Q=Q*(P<7>(one)-x);}
 return {inv(Q),A};
}
I sqrtfloor(I x){ if(x.a<0)throw std::domain_error("negative sqrt"); U l=0,h=S;
 if(x.b>S)h=x.b; // safe bound if x>=1.
 while(h-l>1){U m=l+(h-l)/2;if(Int(m)*m<Int(x.a)*S)l=m;else h=m;}
 return lo(point(l));
}
bool radial_tight_cut(const B7& a,I at) {
   // Use a sharper pole upper bound: bracket D0-d1*p-K Lambda(p). For the
   // region's upper p0 below previous hazard sum use lower-weight benefits.
   I Qup=Qhi(a),Qlw=Qlo(a),AloI;
   std::array<I,8> pref;pref[0]=zero;
   std::array<I,8> surv;surv[0]=one;
   for(int k=0;k<7;k++){pref[k+1]=pref[k]+a[k];surv[k+1]=surv[k]*(one-a[k]);AloI=AloI+lo(a[k]);}
   I t=hi((Qup-one-AloI)/(Qup-one));
   U L=0,R=t.b;
   for(int k=0;k<6;k++){
      if(R-L<=1) break;
      U m=L+(R-L)/2;I p=point(m),extra;
      // All g_j(p)≥a_j(p−p_j)P_i/P_j at live edges. Product ratios
      // lower bound by full suffix survival. This harmless simplification
      // only affects how much lower than d0/d1 the bound may become.
      for(int i=0;i<7;i++){
        I suffix(one);for(int j=i+1;j<7;j++)suffix=suffix*(one-a[j]);
        I g=lo(a[i])*lo(suffix)*pos(p-hi(pref[i+1]));
        extra=extra+g*(two-hi(surv[i]));
      }
      if(((Qup-one)*(one-p)-AloI-K*extra).b<=0)R=m;
      else L=m;
   }
   t=point(R);
   std::array<Dual<P<7>>,7>b;
   for(int j=0;j<7;j++)b[j]=Dual<P<7>>(P<7>::var(cx(a[j]),dx(a[j]),j));
   Dual<P<7>> r{P<7>(at),P<7>(one)};
   auto f=score(b,r);
   I B=absI(f.d.v)+f.d.n[1]+f.d.n[2]+f.d.g;
   I Lb=Qlw-hi(B);
   if(Lb.a<=0)return false;
   I s0=sqrtfloor(Qlw)+sqrtfloor(lo(Lb));
   if(s0.a<=0)return false;
   I beta=hi((at+t)/(s0*s0));
   auto proof=f.c-P<7>(beta)*(f.d*f.d);
   return positive_poly(proof,true);
}
struct C{long geo=0,act=0,shell=0,lin=0,quad=0,local=0,split=0;int dep=0;};
bool lowerbound(U& l,U h,I target,I coef) {
  // root of monotone x+coef*x² at target. Update only by proved negative side.
  U ll=l,rr=h;
  for(int i=0;i<12&&rr-ll>1;i++){
      U m=ll+(rr-ll)/2;I x=point(m);
      if((x+coef*x*x-target).b<=0)ll=m;else rr=m;
  }
  l=ll;return true;
}
bool upperbound(U l,U& h,I target,I coef) {
  U ll=l,rr=h;
  for(int i=0;i<12&&rr-ll>1;i++){
      U m=ll+(rr-ll)/2;I x=point(m);
      if((x+coef*x*x-target).a>=0)rr=m;else ll=m;
  }
  h=rr;return true;
}
bool tighten(B7& a,C& n){
  for(int pass=0;pass<2;pass++){
    for(int j=1;j<7;j++){
      if(a[j].b<a[j-1].a)return false;
      a[j].a=std::max(a[j].a,a[j-1].a);
    }
    for(int j=5;j>=0;j--){
      if(a[j].a>a[j+1].b)return false;
      a[j].b=std::min(a[j].b,a[j+1].b);
    }
    I u=a[5],v=a[6],g=v-u;
    if((g-u*u/I(37)).b<0||(g-I(3)*u*u).a>0)return false;
    I b=lo(u)+lo(u)*lo(u)/I(37),c=hi(u)+I(3)*hi(u)*hi(u);
    if(b.a>v.b||c.b<v.a)return false;
    a[6]=I(std::max(v.a,b.a),std::min(v.b,c.b));
    lowerbound(a[5].a,a[5].b,lo(a[6]),I(3));
    upperbound(a[5].a,a[5].b,hi(a[6]),I::q(1,37));
    if(a[5].a>a[5].b)return false;
    // Total floor and cap for remaining hazards. Exact min/max totals,
    // directly sum all other rank endpoint contributions.
    for(int j=0;j<7;j++){
      U l=0,h=0;
      for(int k=0;k<7;k++)if(k!=j){l+=a[k].a;h+=a[k].b;}
      a[j].a=std::max(a[j].a,AMIN.a-h);
      a[j].b=std::min(a[j].b,AMAX.b-l);
      if(a[j].a>a[j].b)return false;
    }
    I hiSum;for(int j=1;j<7;j++)hiSum=hiSum+hi(a[j]);
    // A≤40 a1 -> suffix + a1 ≤40 a1 -> a1≥suffix/39.
    I lsum;for(int j=1;j<7;j++)lsum=lsum+lo(a[j]);
    a[0].a=std::max(a[0].a,(lsum/I(39)).a);
    I asuf;for(int j=1;j<7;j++)asuf=asuf+a[j];
    // Combined sorted rank sum bound for a_i from the total moment and known
    // upper/lower unaffected ranks (rank-dominating envelopes).
    for(int j=0;j<7;j++){
       U l=0,h=0;for(int k=0;k<j;k++)l+=a[k].a;
       for(int k=j+1;k<7;k++)h+=a[k].b;
       // if a_j ≥ x then each later rank ≥ max(x,later lb); in particular
       // summing j..6 gives the conservative expression (7−j)x+l.
       // similarly if a_j ≤ x then all preceding ranks ≤x.
       const U lnew=dn(Int(AMIN.a)-h,Int(j+1)), hnew=up(Int(AMAX.b)-l,Int(7-j));
       a[j].a=std::max(a[j].a,lnew);a[j].b=std::min(a[j].b,hnew);
       if(a[j].a>a[j].b)return false;
    }
    if(a[0].a>a[0].b)return false;
  }
  return true;
}
bool basemasks(B7 a,C& n,I& A,I& Q,I& r){
 I aa,ss,l;
 for(int j=0;j<7;j++){aa=aa+a[j];ss=ss+a[j]*a[j];if(j<5)l=l+a[j];}
 if(aa.a>AMAX.b||aa.b<AMIN.a||(aa-I(40)*a[0]).a>0){++n.geo;return false;}
 A=I(std::max(aa.a,AMIN.a),std::min(aa.b,AMAX.b));
 if((A/I(8)-l).a>0 || (ss-I::q(11,28)*A*A).a>0||(ss-A*A/I(7)-I::q(13,200)).a>0){++n.geo;return false;}
 Q=qlo7(a,A);
 // Conditional lower inverse survival on top two coordinates jointly plus
 // soft prefix variance moment from interval pairwise gaps (no radius).
 I u=a[5],v=a[6],T=pos(A-u-v),Vlo(0);
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){I w=pos(lo(a[j])-hi(a[i]));Vlo=Vlo+w*w/I(5);}
 I S=I(1)+Vlo/two+Vlo*Vlo/I(8);
 I prefix_inv=S/pow(one-T/I(5),5);
 // Denominator survives at actual full A even when interval layer broad.
 Q=maximum(Q,lo(prefix_inv/((one-u)*(one-v))));

 if(Q.a>=(K+one).b){++n.act;return false;}
 I rr=maximum(lo(RLO),dlo(Q,A));
 rr=maximum(rr,lo(I::q(3,20)*lo(A)*lo(A)));
 if(rr.a>RHI.b){++n.act;return false;}
 r=I(rr.a,RHI.b);
 return true;
}

I normI(I x){return hi(absI(x));}
I center_score(const std::array<I,7>& a,I r) {
 std::array<M<0>,7>b;
 for(int j=0;j<7;j++)b[j]=M<0>(a[j]);
 return score(b,M<0>(r)).c;
}
// Pure partner prefilter for the exact interval type I of the central solver.
// Includes no scalar assumptions outside FAMILY-INTERIOR and the known odds cap.
struct PGN {I N,p;};                     // p is the actual first derivative
struct PGDiff {I S,E;};                  // slope divided differences; repeated-right curvature
struct PGShape {
 const P7& a; I r,D;
 std::array<I,5> pre,prod;
 PGShape(const P7& a,I r,I D):a(a),r(r),D(D),pre{},prod{}{
   pre[0]=r;prod[0]=one;
   for(int j=0;j<4;++j){pre[j+1]=pre[j]+a[j];prod[j+1]=prod[j]*(one-a[j]);}
 }
 I h(int i,int j) const {I x=a[j]; for(int k=j+1;k<i;++k)x=x*(one-a[k]);return x;}
 PGN val(int i,I t) const {
   I L=pre[i]+t,N=L-D,Nt=one;
   for(int j=0;j<i;++j){
     const I z=h(i,j), s=z*(one-t), g=pos(a[j]-s);
     auto n=val(j,s); N=N+g*n.N;Nt=Nt+z*(n.N-g*n.p);
   }
   N=N/L;return {N,(Nt-N)/L};
 }
 PGDiff diff(int i,I t,I u) const {
   const I e=pre[i],el=e+t,eu=e+u;
   I ns=D,ne=zero;
   for(int j=0;j<i;++j){
     const I z=h(i,j),x=z*(one-t),y=z*(one-u),gu=pos(a[j]-y);
     auto child=diff(j,x,y);
     const I v=val(j,x).N;
     ns=ns+(z*(one+e)-a[j])*v-el*z*gu*child.S;
     ne=ne+z*z*(child.S+gu*child.E);
   }
   I S=ns/(el*eu);return {S,(S+ne)/eu};
 }
 I deflate(int i,I u,PGN n1) const {
   I N=n1.p;
   for(int j=0;j<i;++j){
     const I z=h(i,j), y=z*(one-u), gu=pos(a[j]-y);
     auto dd=diff(j,z,y);N=N+z*z*(dd.S+gu*dd.E);
   }
   return N/pre[i];
 }
};

I pg_h_bounds(const P7& a,I r){
 I p=zero,H=zero,A=zero;
 for(I x:a)A=A+x;
 for(I x:a){H=H+x/(r+p);p=p+x;}
 // True tree support is descending along each path, and each weight ratio
 // at the incoming rank j is at most a_j/(r+p_{j-1}). Counting all subsets
 // gives H<=A/r by telescoping even if some subsets are excluded.
 return I(H.a,(A/r).b);
}

I pg_h_bounds_tighter(const P7& a,I r){
 I A=zero,low=zero,upper=zero,pairs=zero;
 std::array<I,7> p;
 for(int j=0;j<7;++j){p[j]=A;A=A+a[j];}
 for(int j=0;j<7;++j){
   const I w=a[j]/(r+p[j]);low=low+w;pairs=pairs+a[j]*p[j];
   I cap=one, q=one;
   for(int l=j-2;l>=0;--l){
     q=q*(one-a[l+1]);
     cap=cap*(one+a[l]*pos(one-q)/(r+p[l]));
   }
   upper=upper+w*cap;
 }
 return I(low.a,std::min({upper.b,(A/r).b,(low+pairs/(two*r)).b}));
}

I pg_gap(const P7& a,I r,int which){
 const I k(I::q(204903,45097).a,K.b);
 I A=zero,q=one;
 for(I x:a){A=A+x;q=q*(one-x);}
 const I d=(one+r)*(one/q-one)-A;
 I DD=pos(d/k);
 if(DD.a>r.b)throw std::domain_error("no active point");
 DD.b=std::min(DD.b,r.b);
 PGShape p(a,r,DD);
 const I H=pg_h_bounds_tighter(a,r);
 const int i=which;
 const I u=a[i],v=a[i+1],w=a[i+2],gap=pos(v-u),T=u*v,B=u+(one-u)*v,L=p.pre[i]+u+v;
 const I y=u*(one-v),sig=(one-v)/(one-u);
 const PGN nu=p.val(i,u),ny=p.val(i,y),nb=p.val(i,B);
 const I W=nu.p+(nu.N+H/k+w*(one-T/L)*(one+ny.N-nb.N)/L)/(one-u);
 I answer=gap*W-u*u*p.deflate(i,u,nu)+w*T*sig*ny.p/L;
 if(which==3){
   const I z=a[6],t=one-w,E=L+w,s=B+(one-B)*w,
        y1=y*t,j1=u+(one-u)*v*t,x1=u*(one-v*t),e1=p.pre[i]+u+v*t;
   const I dg=gap/(one-u),yd=t*sig,xd=w+yd;
   const I coeff=v*w*T*t/e1;
   const I cd=w*t*((-sig*T+v*dg)/e1-v*T*(w+t*dg)/(e1*e1));
   auto ny1=p.val(i,y1),nj1=p.val(i,j1),nx1=p.val(i,x1);
   const I ncomb=one+nx1.N-nj1.N;
   const I M=(u-y1)*ny1.N+v*w*nj1.N+coeff*ncomb;
   const I Md=(one-yd)*ny1.N+(u-y1)*ny1.p*yd-sig*w*nj1.N+v*w*nj1.p*w
              +cd*ncomb+coeff*(nx1.p*xd-nj1.p*w);
   const I ratio=((p.pre[i]+s)*(p.val(i,s).N-one)+M)/E;
   answer=answer+z*(Md-dg*ratio)/E;
 }
 return answer;
}

bool penultimate_impossible(const P7& a,I rr){
 try {
   const I g=pg_gap(a,rr,4);
   return g.a>0||g.b<0;
 } catch(const std::overflow_error&) {return false;}
   catch(const std::domain_error&) {return false;}
}

bool stationary_excl(const P7& a,I rr){
 // Must be own-odds derivatives at hypothetically stationary welfare,
 // not raw residual derivatives at comparison cap.
 static const I kk(I::q(204903,45097).a,K.b);
 // Narrow radial root bracket uniformly for actual k in [Klo,K].
 std::array<Dual<M<0>>,7> ss;
 for(int j=0;j<7;j++)ss[j]=Dual<M<0>>(M<0>(a[j]));
 U l0=rr.a,h0=rr.b,l1=l0,h1=h0;
 for(int k=0;k<8;k++){
   U m=l0+(h0-l0)/2;
   auto f=score(ss,Dual<M<0>>(M<0>(point(m)),M<0>(one)),Dual<M<0>>(M<0>(kk)));
   if(f.d.c.b<0)l0=m;else h0=m;
 }
 for(int k=0;k<8;k++){
   U m=l1+(h1-l1)/2;
   auto f=score(ss,Dual<M<0>>(M<0>(point(m)),M<0>(one)),Dual<M<0>>(M<0>(kk)));
   if(f.d.c.a>0)h1=m;else l1=m;
 }
 if(h1<l0)return true;
 I radial(l0,h1);
 if(penultimate_impossible(a,radial))return true;
 std::array<M<7>,7>x;
 for(int j=0;j<7;j++){x[j]=M<7>(a[j]);x[j].d[j]=one;}
 auto val=score(x,M<7>(radial),M<7>(kk));
 // Candidate has zero derivative F_k in each physical hazard direction.
 // Stationarity with fixed radial r works since (a,r) is an open domain.
 for(int j=0;j<7;j++)if(val.d[j].a>0||val.d[j].b<0)return true;
 return false;
}

const std::array<I,8> sharp_c{
 I::q(4760680601235337LL,100000000000000000LL), I::q(5984306365801384LL,100000000000000000LL),
 I::q(6920035735860930LL,100000000000000000LL), I::q(7606150911247396LL,100000000000000000LL),
 I::q(8134556283793388LL,100000000000000000LL), I::q(8576519534704256LL,100000000000000000LL),
 I::q(8980632879611126LL,100000000000000000LL), 
 (one-I::q(91667995119086908LL,100000000000000000LL))/I::q(91667995119086908LL,100000000000000000LL)};

static I center(int j){return cx(sharp_c[j]);}
bool captured(const P7& a,I rr){
 const I cc(I::q(204903,45097).a,K.b);
 const U R=I::q(1,40).a;
 for(int j=0;j<7;j++){
   const U m=center(j).a;
   if(a[j].a<m-R||a[j].b>m+R)return false;
 }
 const U m=center(7).a,L=m-R,H=m+R;
 if(rr.a>=L&&rr.b<=H)return true;
 Dual<M<0>> rlo{M<0>(point(L)),M<0>(one)},rhi{M<0>(point(H)),M<0>(one)};
 std::array<Dual<M<0>>,7>b;for(int j=0;j<7;j++)b[j]=Dual<M<0>>(M<0>(a[j]));
 if(rr.a<L&&score(b,rlo,Dual<M<0>>(M<0>(cc))).d.c.b>=0)return false;
 if(rr.b>H&&score(b,rhi,Dual<M<0>>(M<0>(cc))).d.c.a<=0)return false;
 return true;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 const int branch=argv[1][0]-'0';
 if(branch<0||branch>3||argv[1][1])return 2;
 const I f=I::q(177,20480),mx=I::q(89+branch,1000);
 B7 b;
 for(int j=0;j<7;j++)b[j]=I(f.a,mx.b);
 b[6].a=I::q(88+branch,1000).a;
 std::vector<std::pair<B7,int>> q{{b,0}};C c;
 long cap=300000;
 while(!q.empty()){
  auto [x,d]=q.back();q.pop_back();
  if(!tighten(x,c)){c.geo++;continue;}
  I AA,QQ,rr;
  if(!basemasks(x,c,AA,QQ,rr))continue;
  if(cheap(x,AA,QQ,rr)){c.shell++;continue;}
  auto a0=I::q(833,9167);
  U w=0;for(I y:x)w=std::max(w,y.b-y.a);
  if(w<S/15)try{
    if(captured(x,rr)){c.local++;continue;}
    if(w<S/200)a0=guess(x);
    a0=maximum(a0,lo(rr));
    if(first_order<7>(x,QQ,a0)){c.lin++;continue;}
    if(radial_tight_cut(x,a0)){c.quad++;continue;}
    if(w<S/120 && stationary_excl(x,rr)){c.lin++;continue;}
  }catch(const std::overflow_error&){}catch(const std::domain_error&){}
  if(c.split>=cap||d>=70){
    std::cerr<<"UNRESOLVED "<<c.geo<<","<<c.act<<","<<c.shell<<","<<c.lin<<","<<c.quad<<","<<c.local<<","<<c.split<<","<<c.dep<<std::endl;
    for(I y:x)std::cerr<<double(y.a)/S<<".."<<double(y.b)/S<<" ";std::cerr<<std::endl;
    return 1;
  }
  const int wj[7]={1,1,1,1,1,1,3};int j=0;for(int i=1;i<7;i++)if(Int(x[i].b-x[i].a)*wj[i]>Int(x[j].b-x[j].a)*wj[j])j=i;
  const U l=x[j].a,u=x[j].b,m=widen((Int(l)+u)/2);
  if(!(l<m&&m<u))throw std::runtime_error("mesh");
  auto y=x;x[j]=I(l,m);y[j]=I(m,u);
  q.push_back({x,d+1});q.push_back({y,d+1});c.split++;c.dep=std::max(c.dep,d);
  if(c.split%3000==0)std::cerr<<"progress "<<c.geo<<","<<c.act<<","<<c.shell<<","<<c.lin<<","<<c.quad<<","<<c.local<<","<<c.split<<","<<c.dep<<std::endl;
 }
 if(c.geo+c.act+c.shell+c.lin+c.quad+c.local!=c.split+1)throw std::runtime_error("count mismatch");
 std::cout<<"PASS branch "<<branch<<" "<<c.geo<<","<<c.act<<","<<c.shell<<","<<c.lin<<","<<c.quad<<","<<c.local<<","<<c.split<<","<<c.dep<<std::endl;
}
