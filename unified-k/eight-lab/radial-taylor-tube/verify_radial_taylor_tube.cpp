// Exact dyadic Taylor-model proof of a seven-hazard, all-radial tube.
// Requires GCC or Clang with __int128.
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
I inv(I x){if(x.a<=0)throw std::domain_error("nonpositive reciprocal");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
const I zero(0),one(1),two(2),K=I::q(204903,45097);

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
template<class T> Pair<T> rec(const std::array<T,7>& a,int j,T t,T r){
   T p=t;for(int k=0;k<j;++k)p=p+a[k];
   T ir=inv(r+p),pr(one);
   Pair<T> z{T(one),ir};
   for(int k=j-1;k>=0;--k){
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
    auto u=rec(a,j,T(zero),r);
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
  P7 rounded_cube;
  for(int j=0;j<7;++j){
    const I c=cx(a[j]), d=dx(a[j]);
    rounded_cube[j]=I((c-d).a,(c+d).b);
    if(rounded_cube[j].a<=0||rounded_cube[j].b>=S)
      throw std::domain_error("nonphysical rounded Taylor cube");
    b[j]=Dual<P<N>>(P<N>::var(c,d,j));
  }
  Dual<P<N>> r{P<N>(r0),P<N>(one)};
  auto val=score(b,r);
  I LL=Qlo(rounded_cube),t=simple_upper_cut(rounded_cube);
  I B=absI(val.d.v)+val.d.n[1]+val.d.n[2]+val.d.g;
  if(B.b>=LL.a)return false;
  // Rather than debit max B^2 over the entire box, preserve curvature
  // by carrying its polynomial and divide by a certified shared scalar.
  I delta=hi((r0+t)/(I(4)*(LL-hi(B))));
  P<N> p=val.c-P<N>(delta)*(val.d*val.d);
  return positive_poly(p,true);
}

const std::array<U,7> A0{47600000,59800000,69200000,76100000,81300000,85800000,89800000}, P0{46284050,57747580,66557800,73042710,78016930,82123450,111121450};
P7 tube(I theta,I rt=I::q(1,5000)){
 P7 B;
 for(int j=0;j<7;++j){
   I ctr=I::q(A0[j],1000000000)+theta*I::q(P0[j]-A0[j],1000000000);
   B[j]=I((ctr-rt).a,(ctr+rt).b);
   if(B[j].a<=0 || B[j].b>=S)throw std::domain_error("physical hazard box");
 }
 return B;
}
void go(U l,U h,int d,std::array<int,3>& st){
 const P7 a=tube(I(l,h));
 bool good=false; I p;
 try{p=guess(a);if(p.a<=0)throw std::domain_error("nonpositive anchor");
     good=check_tight_radius<7>(a,p);
 }catch(const std::overflow_error&){}catch(const std::domain_error&){}
 if(good){
   ++st[0];st[1]=std::max(d,st[1]);
   std::cout<<"leaf "<<l<<" "<<h<<" anchor "<<p.a<<std::endl;
   return;
 }
 if(d>=20 || h-l<=1)throw std::runtime_error("unverified box at mesh guard");
 const U m=l+(h-l)/2;
 ++st[2];go(l,m,d+1,st);go(m,h,d+1,st);
}
int main(){
 std::array<int,3> st{};
 go(0,S,0,st);
 if(st[0]!=st[2]+1||st[0]!=4||st[1]!=3||st[2]!=3)
   throw std::runtime_error("unexpected binary tube cover");
 std::cout<<"PASS tube radius 1/5000 over all r>0; leaves "<<st[0]<<" depth "<<st[1]<<" splits "<<st[2]<<std::endl;
}
