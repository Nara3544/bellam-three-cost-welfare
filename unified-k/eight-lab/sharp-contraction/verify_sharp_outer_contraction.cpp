// Exact conditional stationary contraction into A2's local box, for the sharp eight-cost diagonal value. 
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
const std::array<I,8> sharp_c{
 I::q(4760680601235337LL,100000000000000000LL), I::q(5984306365801384LL,100000000000000000LL),
 I::q(6920035735860930LL,100000000000000000LL), I::q(7606150911247396LL,100000000000000000LL),
 I::q(8134556283793388LL,100000000000000000LL), I::q(8576519534704256LL,100000000000000000LL),
 I::q(8980632879611126LL,100000000000000000LL), 
 (one-I::q(91667995119086908LL,100000000000000000LL))/I::q(91667995119086908LL,100000000000000000LL)};
const I upper=I::q(45436146362329342LL,10000000000000000LL);
const I sharp_k(K.a,upper.b);
const int sharp_y[8][8]={{33034,2371,-1254,-3641,-5164,-6236,-7117,9149},
 {2371,46378,-2558,-5666,-7654,-9064,-10238,6543},
 {-1254,-2558,57362,-7024,-9246,-10826,-12149,4169},
 {-3641,-5666,-7024,66519,-10280,-11938,-13333,2685},
 {-5164,-7654,-9246,-10280,74286,-12856,-14297,1842},
 {-6236,-9064,-10826,-11938,-12856,81093,-15318,1345},
 {-7117,-10238,-12149,-13333,-14297,-15318,87324,1021},
 {9149,6543,4169,2685,1842,1345,1021,37247}};
static I center(int j){return cx(sharp_c[j]);}
I contraction(U radius,int row){
  typedef P<8> T;
  std::array<Dual<T>,8> z;
  for(int j=0;j<8;++j)z[j]=Dual<T>(T::var(center(j),point(radius),j),T(I::q(sharp_y[row][j],1000000)));
  std::array<Dual<T>,7>a;std::copy_n(z.begin(),7,a.begin());
  const T f=score(a,z[7],Dual<T>(T(sharp_k))).d;
  const T out=(z[row].c-T(center(row)))-f;
  const I total=absI(out.v)+out.n[1]+out.n[2]+out.g;
  return hi(total);
}

int main(){
 // Pure rational coordinate changes; no search, fitting or floating-point predicate in the replay.
 const U want[5]={17556634068LL,10061697683LL,2730126329LL,164753977LL,1599594LL};
 U R=I::q(1,200).b;
 for(int step=0;step<5;++step){
  U new_R=0;
  for(int i=0;i<8;++i)new_R=std::max(new_R,contraction(R,i).b);
  if(new_R!=want[step]||new_R>=R)throw std::runtime_error("contraction replay");
  R=new_R;
 }
 // Subset inclusion in A2's displayed dyadic Hessian box, using its
 // unexpanded endpoints (more restrictive than the actual proof).
 const int a2_lo[8]={12478,15686,18139,19938,21323,22481,23541,240301};
 const int a2_hi[8]={12481,15689,18142,19941,21326,22484,23544,240304};
 for(int i=0;i<8;++i){
  I box(widen(Int(center(i).a)-R),widen(Int(center(i).b)+R));
  if(i==7)box=inv(one+box);  // r -> physical x
  if(box.a<=I::q(a2_lo[i],1<<18).b || box.b>=I::q(a2_hi[i],1<<18).a)
     throw std::runtime_error("not inside A2");
 }
 // Exact K_w cap has a larger implied welfare than the independently
 // replayed strict rational witness upper 819612280863820576/10^18.
 const Int U_num=45436146362329342LL,U_den=10000000000000000LL;
 const Int W_num=819612280863820576LL,W_den=1000000000000000000LL;
 if(U_num*W_den<=W_num*(U_num+U_den))
    throw std::runtime_error("odds cap is not above witness upper");
 std::cout<<"PASS local stationary contraction "<<R<<"/"<<S<<" into A2, exact witness comparison\n";
}
