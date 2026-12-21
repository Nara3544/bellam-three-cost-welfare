// Exact nine-cost stationary capture with locally bootstrapped odds bounds.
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
const I zero(0),one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL);

using P8=std::array<I,8>;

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
template<class T> Pair<T> rec(const std::array<T,8>& a,int j,T t,T r,bool at_left=false){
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
template<class T> T score(const std::array<T,8>&a,T r,T KK=T(K)){
 T A,Q(one),G,H;
 for(int j=0;j<8;++j){A=A+a[j];Q=Q*(T(one)-a[j]);}
 Q=inv(Q);
 for(int j=0;j<8;++j){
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

const std::array<I,9> ref{I::q(41180361674201526LL,1000000000000000000LL), I::q(51168171183488069LL,1000000000000000000LL), I::q(59139445527946961LL,1000000000000000000LL), I::q(65153658880152121LL,1000000000000000000LL), I::q(69786544369037757LL,1000000000000000000LL), I::q(73562307535173829LL,1000000000000000000LL), I::q(76851589573854511LL,1000000000000000000LL), I::q(79919282997401892LL,1000000000000000000LL), I::q(87888242313825454LL,1000000000000000000LL)};
const int y[9][9]={{31158,2651,-325,-2450,-3855,-4823,-5557,-6187,8065},
{2651,43800,-1096,-3878,-5720,-6994,-7967,-8811,6087},
{-325,-1096,54599,-4913,-7007,-8456,-9568,-10536,4110},
{-2450,-3878,-4913,63703,-7850,-9389,-10570,-11603,2747},
{-3855,-5720,-7007,-7850,71440,-10088,-11311,-12382,1918},
{-4823,-6994,-8456,-9389,-10088,78164,-11997,-13100,1418},
{-5557,-7967,-9568,-10570,-11311,-11997,84214,-13886,1100},
{-6187,-8811,-10536,-11603,-12382,-13100,-13886,89874,881},
{8065,6087,4110,2747,1918,1418,1100,881,35717}};
const std::array<int,9> boxLo{5396,6705,7750,8538,9146,9640,10072,10474,120481};
I center(int j){return cx(ref[j]);}
using P9=std::array<I,9>;
bool inlocal(P9 a){
 a[8]=inv(one+a[8]);
 for(int i=0;i<9;i++)
   if(a[i].a<=I::q(boxLo[i],1<<17).b||a[i].b>=I::q(boxLo[i]+3,1<<17).a)return false;
 return true;
}
template<class T> struct Value{T numerator,loss;};
template<class T> Value<T> get_value(const std::array<T,8>&a,T r){
 T A,qq(one),G,H;
 for(int j=0;j<8;++j){A=A+a[j];qq=qq*(T(one)-a[j]);}
 auto Q=inv(qq);
 for(int j=0;j<8;++j){
    auto z=rec(a,j,T(zero),r,true);
    G=G+a[j]*z.G;if(j)H=H+a[j]*z.H;
 }
 auto C=(T(one)+r)*Q,d=(T(one)+r)*(Q-T(one))-A;
 auto leaf=a[0]*(Q-T(one)+(Q-T(one)-A)/r);
 return {C+d*H+leaf,G};
}
I lower_cap(const P9& a){
 std::array<P<9>,9> z;
 for(int i=0;i<9;i++)z[i]=P<9>::var(cx(a[i]),dx(a[i]),i);
 std::array<P<9>,8> h;std::copy_n(z.begin(),8,h.begin());
 auto val=get_value(h,z[8]);
 const U mx=K.a;
 U l=I::q(4,1).a, u=mx;
 for(int k=0;k<22;k++){
   const bool first=k==0;
   const U m=first?l:l+(u-l)/2;
   if(!first && (m==l||m==u))break;
   auto f=val.numerator-P<9>(point(m))*val.loss;
   I W=f.n[1]+f.n[2]+f.g;
   if((f.v-W).a>=0)l=m;
   else if(first)return zero;
   else u=m;
 }
 return point(l);
}

I fixedmap2(const P9& box,int row,I comparator){
 std::array<Dual<P<9>>,9> z;
 for(int i=0;i<9;i++)
   z[i]=Dual<P<9>>(P<9>::var(cx(box[i]),dx(box[i]),i),P<9>(I::q(y[row][i],1000000)));
 std::array<Dual<P<9>>,8> a;std::copy_n(z.begin(),8,a.begin());
 const auto v=z[row].c-score(a,z[8],Dual<P<9>>(P<9>(comparator))).d;
 const I R=v.n[1]+v.n[2]+v.g;
 return v.v+I(-R.b,R.b);
}
bool contract(P9& a,I& kk){
 for(int i=0;i<9;i++){
  const auto v=fixedmap2(a,i,kk);
  if(v.b<a[i].a||v.a>a[i].b)return false;
  a[i].a=std::max(a[i].a,v.a);a[i].b=std::min(a[i].b,v.b);
 }
 return true;
}

bool cliporder(P9& b){
 for(int j=1;j<8;j++)b[j].a=std::max(b[j].a,b[j-1].a);
 for(int j=6;j>=0;j--)b[j].b=std::min(b[j].b,b[j+1].b);
 I A;
 for(int j=0;j<9;j++){if(b[j].a>b[j].b)return false;if(j<8)A=A+b[j];}
 return !(A.a>I::q(79,100).b || A.b<I::q(9,25).a);
}
bool stat_excl(const P9& b,I K){
 std::array<M<9>,9> x;
 for(int j=0;j<9;j++){x[j]=M<9>(b[j]);x[j].d[j]=one;}
 std::array<M<9>,8>a;std::copy_n(x.begin(),8,a.begin());
 const auto f=score(a,x[8],M<9>(K));
 for(int j=0;j<9;j++)if(f.d[j].a>0||f.d[j].b<0)return true;
 return false;
}
struct Br{P9 p;I K;int d;};
int main(){
 const int den=32;
 P9 a;
 I radius=I::q(1,den);
 for(int j=0;j<9;j++)a[j]=center(j)+I(-radius.b,radius.b);
 I K0(I(0).a,K.b);
 std::vector<Br> st{{a,K0,0}};
 long w=0,o=0,e=0,sp=0,it=0,dp=0;
 while(!st.empty()){
   auto [b,kk,d]=st.back();st.pop_back();
   if(!cliporder(b)){o++;continue;}
   bool dead=false, good=false;
   for(int j=0;j<5;j++){
    try{
     const I z=lower_cap(b);kk.a=std::max(kk.a,z.a);
     if(kk.a>kk.b||stat_excl(b,kk)){dead=true;break;}
     U wid=0,wn=0;for(I v:b)wid=std::max(wid,v.b-v.a);
     if(!contract(b,kk)){dead=true;break;}
     if(inlocal(b)){w++;good=true;dead=true;break;}
     for(I v:b)wn=std::max(wn,v.b-v.a);
     if(4*wn>=3*wid)break;
     it++;
    }catch(const std::overflow_error&) {break;}
     catch(const std::domain_error&) {break;}
   }
   if(dead){if(!good)e++;continue;}
   if(sp>=20000||d>=60){std::cerr<<"UNRESOLVED "<<den<<" "<<w<<","<<o<<","<<e<<","<<sp<<","<<it<<","<<dp<<std::endl;return 1;}
   int j=0;for(int k=1;k<9;k++)if(b[k].b-b[k].a>b[j].b-b[j].a)j=k;
   const U l=b[j].a,h=b[j].b,m=l+(h-l)/2;
   if(!(l<m&&m<h))throw std::logic_error("split mesh unavailable");
   auto c=b;b[j]=I(l,m);c[j]=I(m,h);
   st.push_back({b,kk,d+1});st.push_back({c,kk,d+1});
   sp++;dp=std::max(dp,long(d));
   if(sp%1000==0)std::cerr<<"progress "<<den<<" "<<w<<","<<o<<","<<e<<","<<sp<<","<<it<<","<<dp<<std::endl;
 }
 if(w+o+e!=sp+1)throw std::logic_error("packing");
 if(w!=24||o!=0||e!=1889||sp!=1912||it!=282||dp!=18)throw std::logic_error("unexpected deterministic replay counts");
 std::cout<<"PASS radius 1/"<<den<<" "<<w<<","<<o<<","<<e<<","<<sp<<","<<it<<","<<dp<<std::endl;
}
