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


struct QStats{long kept=0,contract=0,excluded=0,splits=0;int depth=0;};
using B8=std::array<I,8>;
const I localRad=I::q(1,200);
I closed_mid(I x) {return point(widen((Int(x.b)+x.a)/2)); }
const I a_lo=I::q(177,20480),a_hi=I::q(3,10),A_lo=I::q(7,20),A_hi=I::q(39,50);
void tighten_order(B8& t,bool& out){
 for(int i=1;i<7;i++)t[i].a=std::max(t[i].a,t[i-1].a);
 for(int i=5;i>=0;i--)t[i].b=std::min(t[i].b,t[i+1].b);
 I A;
 for(int i=0;i<8;i++){if(t[i].a>t[i].b){out=true;return;} if(i<7)A=A+t[i];}
 if(A.a>A_hi.b||A.b<A_lo.a){out=true;return;}
 // This routine does not need sorted hazards for the mathematical map; 
 // the optional sorting masks are true only within the sharp candidate domain.
}
I signed_model(const B8& box,int row){
  typedef P<8> T;
  std::array<Dual<T>,8> z;
  for(int j=0;j<8;++j)z[j]=Dual<T>(T::var(closed_mid(box[j]),dx(box[j]),j),T(I::q(sharp_y[row][j],1000000)));
  std::array<Dual<T>,7>a;std::copy_n(z.begin(),7,a.begin());
  const T f=score(a,z[7],Dual<T>(T(sharp_k))).d;
  const T out=z[row].c-f;
  const I e=out.n[1]+out.n[2]+out.g;
  return out.v+I(-e.b,e.b);
}
bool check_inside(const B8& b){
 for(int i=0;i<8;++i)if((center(i)-lo(localRad)).b>b[i].a||(center(i)+lo(localRad)).a<b[i].b)return false;
 return true;
}
// Strict signed gradient from an inexpensive first-jet interval. 
bool cheap_filter(const B8& b){
 std::array<M<8>,8> x;
 for(int j=0;j<8;++j){x[j]=M<8>(b[j]);x[j].d[j]=one;}
 std::array<M<8>,7>a;std::copy_n(x.begin(),7,a.begin());
 const auto f=score(a,x[7],M<8>(sharp_k));
 for(int j=0;j<8;++j)if(f.d[j].a>0||f.d[j].b<0)return true;
 return false;
}
int main(){
 const U R=I::q(1,28).b;
 B8 box;
 for(int j=0;j<8;++j)box[j]=center(j)+I(-R,R);
 std::vector<std::pair<B8,int>> st{{box,0}};
 QStats s;
 while(!st.empty()){
  auto [b,d]=st.back();st.pop_back();
  bool exc=false;
  tighten_order(b,exc);
  if(exc){s.excluded++;continue;}
  if(check_inside(b)){s.kept++;continue;}
  for(int rep=0;rep<3;rep++){
    bool again=false;
    std::array<int,8> ord;
    for(int j=0;j<8;j++)ord[j]=j;
    std::sort(ord.begin(),ord.end(),[&](int i,int j){return (b[i]-center(i)).b-(b[i]-center(i)).a>(b[j]-center(j)).b-(b[j]-center(j)).a;});
    try {
    if(cheap_filter(b)){exc=true;break;}
    for(int i:ord){
     U w=b[i].b-b[i].a;
     const I v=signed_model(b,i);
     if(v.b<b[i].a||v.a>b[i].b){exc=true;break;}
     b[i].a=std::max(b[i].a,v.a);b[i].b=std::min(b[i].b,v.b);
     if((b[i].b-b[i].a)*4<=3*w&&w>0)again=true;
    }}catch(const std::domain_error&){}catch(const std::overflow_error&){}
    if(exc||!again)break;
    s.contract++;
  }
  if(exc){s.excluded++;continue;}
  if(check_inside(b)){s.kept++;continue;}
  if(s.splits>25000||d>=40)throw std::runtime_error("unresolved");
  int j=0;
  for(int k=1;k<8;k++)if(b[k].b-b[k].a>b[j].b-b[j].a)j=k;
  U l=b[j].a,h=b[j].b,m=l+(h-l)/2;
  if(!(l<m&&m<h))throw std::runtime_error("mesh");
  auto y=b; b[j]=I(l,m);y[j]=I(m,h);
  st.push_back({b,d+1});st.push_back({y,d+1});
  s.splits++;s.depth=std::max(s.depth,d);
  if(s.splits%1000==0)std::cerr<<"progress "<<s.kept<<","<<s.excluded<<","<<s.contract<<","<<s.splits<<","<<s.depth<<std::endl;
 }
 if(s.kept+s.excluded!=s.splits+1)throw std::runtime_error("count mismatch");
 if(s.kept!=20||s.excluded!=773||s.contract!=818||s.splits!=792||s.depth!=15)
    throw std::runtime_error("unexpected deterministic counts");
 std::cout<<"PASS radius 1/28 "<<s.kept<<","<<s.excluded<<","<<s.contract<<","<<s.splits<<","<<s.depth<<"\n";
}
