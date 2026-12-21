// Exact two joined high strips using the verified 5/2 gap.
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
I Qlo(const P8& a){I q(one);for(I x:a)q=q*(one-lo(x));return lo(inv(q));}
I Qhi(const P8& a){I q(one);for(I x:a)q=q*(one-hi(x));return hi(inv(q));}
I simple_upper_cut(const P8& a){
 I L;for(I x:a)L=L+lo(x);
 I aq=Qhi(a);
 return hi((aq-one-L)/(aq-one));
}
I guess(const P8&a){
 std::array<Dual<M<0>>,8> b;
 for(int j=0;j<8;++j)b[j]=Dual<M<0>>(M<0>(cx(a[j])));
 U l=I::q(1,50).a,h=I::q(113,500).b;
 for(int i=0;i<13;++i){
   U m=l+(h-l)/2;
   Dual<M<0>> a0(M<0>(point(m)),M<0>(one));
   if(score(b,a0).d.c.a>0)h=m;else l=m;
 }
 return point(l+(h-l)/2);
}
template<int N> bool check_tight_radius(const P8&a,I r0){
  std::array<Dual<P<N>>,8> b;
  for(int j=0;j<8;++j)b[j]=Dual<P<N>>(P<N>::var(cx(a[j]),dx(a[j]),j));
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
 const I rmin=I::q(1,50),den=K+one-lo(q);
 if(den.a<=0)return lo(rmin); // This additional activation gate is optional.
 return maximum(lo(rmin),lo(pos(lo(q)-one-hi(A))/den));
}
I qlo8(const P8& a,I A){
 I r=Qlo(a),A0=lo(A),b=lo(a.back());
 I Q=prob_lo(A0,8);
 if(b.a>(hi(A)/I(8)).b && A.a>=b.a){
    I P=(one-b)*pow(one-(A0-b)/I(7),7);
    Q=maximum(Q,lo(inv(P)));
 }
 return maximum(r,Q);
}
I inv_rootH(const P8& a,I r) {
 I p,ans;
 for(int j=0;j<8;++j){ans=ans+a[j]/(r+p);p=p+a[j];}
 return ans;
}
bool cheap(const P8& a,I A,I Q,I rr){
  I g=hi(A),r=lo(rr),qa=lo(Q);
  I eps;for(int i=0;i<=4;++i){I p=g*I::q(i,4);eps=eps+I(i==0||i==4?1:2)*p*p/(r+p);}
  I gg=hi(g+I::q(3,56)*g*eps);
  I h=maximum(lo(inv_rootH(a,hi(rr))),Hroot_lo(A,rr,8));
  I d=pos(lo((one+r)*(qa-one)-g));
  return ((one+r)*qa+d*(h+(gg-g)/(hi(rr)+g))-K*gg).a>0;
}

template<int N> bool first_order(const P8& a,I q,I at){
  // Minimal exact first-order check before expensive second-order model.
  std::array<Dual<M<N>>,8> b,mid;
  for(int j=0;j<8;++j) {
    M<N> e(a[j]),g(cx(a[j]));e.d[j]=one;g.d[j]=one;
    b[j]=Dual<M<N>>(e);mid[j]=Dual<M<N>>(g);
  }
  Dual<M<N>> r{M<N>(at),M<N>(one)};
  auto val=score(b,r),c=score(mid,r);
  I B=c.d.c,F=c.c.c;
  for(int j=0;j<8;++j){
     I dif=a[j]-cx(a[j]);B=B+val.d.d[j]*dif;F=F+val.c.d[j]*dif;
  }
  I D0=lo(F),BB=hi(absI(B)),Z=lo(q),t=simple_upper_cut(a);
  return BB.b<Z.a && (D0-(at+t)*BB*BB/(I(4)*(Z-BB))).a>0;
}



const std::array<I,9> cap_center{I::q(41180361674201526LL,1000000000000000000LL), I::q(51168171183488069LL,1000000000000000000LL), I::q(59139445527946961LL,1000000000000000000LL), I::q(65153658880152121LL,1000000000000000000LL), I::q(69786544369037757LL,1000000000000000000LL), I::q(73562307535173829LL,1000000000000000000LL), I::q(76851589573854511LL,1000000000000000000LL), I::q(79919282997401892LL,1000000000000000000LL), I::q(87888242313825454LL,1000000000000000000LL)};
using P9=std::array<I,9>;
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


// Exact signed-residual radial derivative; arithmetic delegated to caller's T.
template<class T,std::size_t L> struct RadialStable {
 const std::array<T,L>& a;
 std::array<T,L+1> p,J,V,s,w;
 RadialStable(const std::array<T,L>& aa):a(aa),p{},J{},V{},s{},w{} {
   T P(one);
   for(std::size_t i=0;i<L;++i){
     p[i+1]=p[i]+a[i];
     V[i+1]=V[i]+a[i]*J[i];
     J[i+1]=J[i]+a[i]*P;
     P=P*(T(one)-a[i]);
   }
   for(int i=int(L)-1;i>=0;--i){
     s[i]=(s[i+1]+a[i])/(T(one)-a[i]);
     w[i]=w[i+1]+a[i]*s[i];
   }
 }
 struct ER{T e,dr;};
 ER eval(int i,T t,T r,T kp,bool rootchild=false)const{
   T b=r+p[i]+t,ib=inv(b),P(one);
   T n=w[i]-kp*V[i]-(s[i]+kp*J[i])*t, nr;
   for(int j=i-1;j>=0;--j){
     if(rootchild&&j==i-1){P=P*(T(one)-a[j]);continue;}
     T u=a[j]*P*(T(one)-t),g=mp(a[j]-u);
     auto c=eval(j,u,r,kp);
     n=n+g*c.e;nr=nr+g*c.dr;
     P=P*(T(one)-a[j]);
   }
   T v=n*ib;
   return {v,(nr-v)*ib};
 }
 ER both(T rad,T kval)const{
   const T Q=T(one)+s[0],kp=T(one)+kval;
   ER f{(T(one)+rad)*Q+(s[0]-kval)*p[L],Q};
   for(std::size_t i=0;i<L;++i){
      const ER t=eval(int(i),T(zero),rad,kp,true);
      f.e=f.e+a[i]*t.e;
      f.dr=f.dr+a[i]*t.dr;
   }
   return f;
 }
 T deriv(T r,T k)const{
   T ans=T(one)+s[0],kp=T(one)+k;
   for(std::size_t j=0;j<L;++j)ans=ans+a[j]*eval(int(j),T(zero),r,kp,true).dr;
   return ans;
 }
};
// I is the caller's outward interval, r0 must be a single exact dyadic point.
// Q.lo and pole_cut.hi are a true lower Q and upper last-positive-pole on the box.
I radial_stable_bracket(I B,I r0,I Q,I pole_cut,I existing){
  const I sc=hi(r0+hi(pole_cut)),q=lo(Q);
  I e;
  const I y=hi(pos(hi(B))/q);
  if(y.b<one.a){
    e=hi(sc*y/(two-y)); existing.a=std::max(existing.a,(r0-e).a);
  }
  e=hi(sc*pos(-lo(B))/(two*q));
  existing.b=std::min(existing.b,(r0+e).b);
  return existing; // Empty bracket (if a>b) can rule out stationarity.
}


const I RLO=I::q(1,50),RHI=I::q(113,500),AMIN=I::q(9,25),AMAX=I::q(79,100);
struct Counts {U geo=0,act=0,sl=0,lin=0,quad=0,rad=0,local=0,split=0;int depth=0;};
bool tight(P8& a,I &A){
 for(int it=0;it<2;it++){
  for(int j=1;j<8;j++)a[j].a=std::max(a[j].a,a[j-1].a);
  for(int j=6;j>=0;j--)a[j].b=std::min(a[j].b,a[j+1].b);
  for(auto t:a)if(t.a>t.b)return false;
  U su=0;for(int i=1;i<8;i++)su+=a[i].a;
  a[0].a=std::max(a[0].a,dn(su,49));
  for(int j=0;j<8;j++){
    U p=0,q=0;
    for(int k=0;k<j;k++)p+=a[k].a;
    for(int k=j+1;k<8;k++)q+=a[k].b;
    a[j].a=std::max(a[j].a,dn(AMIN.a-q,j+1));
    a[j].b=std::min(a[j].b,up(AMAX.b-p,8-j));
    U nl=0,nu=0;for(int k=0;k<8;k++)if(k!=j){nl+=a[k].a;nu+=a[k].b;}
    a[j].a=std::max(a[j].a,AMIN.a-nu);
    a[j].b=std::min(a[j].b,AMAX.b-nl);
    if(a[j].a>a[j].b)return false;
  }
 }
 I SS;for(I x:a){A=A+x;SS=SS+x*x;}
 if(A.b<AMIN.a||A.a>AMAX.b)return false;
 A=I(std::max(A.a,AMIN.a),std::min(A.b,AMAX.b));
 return !((SS-A*A*I::q(3,8)).a>0 || (SS-A*A/I(8)-I::q(13,200)).a>0);
}

// Enforce v-u≤3u² from the exact adopted top gap theorem.
bool gap_tight(P8& a,I A){
 const I z=lo(a[7]);
 if((z-hi(a[6])-I::q(5,2)*hi(a[6])*hi(a[6])).a>0)return false;
 U l=a[6].a,h=a[6].b;
 for(int j=0;j<16&&h-l>1;j++){
  U m=l+(h-l)/2;I x=point(m);
  if((z-x-I::q(5,2)*x*x).a>0)l=m;else h=m;
 }
 a[6].a=l;
 I hiV=hi(a[6])+I::q(5,2)*hi(a[6])*hi(a[6]);
 a[7].b=std::min(a[7].b,hiV.b);
 if(a[7].a>a[7].b)return false;
 const I u=lo(a[6]),v=lo(a[7]);
 I maxLow=hi(hi(A)-u-v);
 for(int k=0;k<6;k++){
   I other;
   for(int j=0;j<6;j++)if(j!=k)other=other+lo(a[j]);
   a[k].b=std::min(a[k].b,(maxLow-other).b);
   if(a[k].a>a[k].b)return false;
 }
 return true;
}
I QloSharp(const P8& a,I A){
 I v=qlo8(a,A);
 // Independent inverse survival of six-rank prefix with stronger Jain variance; exact endpoints preserve sorting.
 const I T=pos(A-a[6]-a[7]);
 I V;
 for(int j=0;j<6;j++)for(int k=j+1;k<6;k++){I d=pos(lo(a[k])-hi(a[j]));V=V+d*d/I(6);}
 const I c=lo(((one+V/two+V*V/I(8)))/(pow(one-T/I(6),6)*(one-a[6])*(one-a[7])));
 return maximum(v,c);
}
I sqrt_l(I b){
 if(b.a<=0)throw std::domain_error("bad sqrt");
 U l=0,u=std::max(S,b.b);
 while(u-l>1){U m=l+(u-l)/2;if(Int(m)*m<Int(b.a)*S)l=m;else u=m;}
 return point(l);
}
I cut(const P8& a){
 I upper=Qhi(a),A;
 for(auto x:a)A=A+lo(x);
 I t=hi((upper-one-A)/(upper-one)); U l=0,u=t.b;
 std::array<I,9>pre,surv;pre[0]=zero;surv[0]=one;
 for(int j=0;j<8;j++){pre[j+1]=pre[j]+a[j];surv[j+1]=surv[j]*(one-a[j]);}
 for(int k=0;k<5&&u-l>1;k++){
   U p=l+(u-l)/2;I L=point(p),term;
   for(int j=0;j<8;j++){I suffix=one;for(int i=j+1;i<8;i++)suffix=suffix*(one-a[i]);term=term+lo(a[j])*lo(suffix)*pos(L-hi(pre[j+1]))*(two-hi(surv[j]));}
   if(((upper-one)*(one-L)-A-K*term).b<=0)u=p;
   else l=p;
 }
 return point(u);
}

bool stable_first(const P8& a,I q,I at){
 std::array<M<8>,8> b,mid;
 for(int j=0;j<8;j++) {
    b[j]=M<8>(a[j]);b[j].d[j]=one;
    mid[j]=M<8>(cx(a[j]));mid[j].d[j]=one;
 }
 RadialStable<M<8>,8> z(b),zz(mid);
 auto vd=z.both(M<8>(at),M<8>(K)),c=zz.both(M<8>(at),M<8>(K));
 I B=c.dr.c,F=c.e.c;
 for(int j=0;j<8;j++){
    I dif=a[j]-cx(a[j]);B=B+vd.dr.d[j]*dif;F=F+vd.e.d[j]*dif;
 }
 I D0=lo(F),BB=hi(absI(B)),Z=lo(q),t=simple_upper_cut(a);
 return BB.b<Z.a && (D0-(at+t)*BB*BB/(I(4)*(Z-BB))).a>0;
}
bool m2_proof(const P8& a,I at,I cutP){
 std::array<P<8>,8>x;
 for(int j=0;j<8;j++)x[j]=P<8>::var(cx(a[j]),dx(a[j]),j);
 RadialStable<P<8>,8> z(x);
 const auto f=z.both(P<8>(at),P<8>(K));
 const I B=hi(absI(f.dr.v)+f.dr.n[1]+f.dr.n[2]+f.dr.g), Q=Qlo(a),L=Q-B;
 if(L.a<=0)return false;
 const I roots=sqrt_l(Q)+sqrt_l(L);
 return positive_poly(f.e-P<8>(hi((at+cutP)/(roots*roots)))*(f.dr*f.dr),true);
}
bool get_capture(const P8&a,I r){
 const U dia=I::q(1,32).a;
 for(int j=0;j<8;j++){
   const U z=cx(cap_center[j]).a;
   if(a[j].a<z-dia||a[j].b>z+dia)return false;
 }
 const U z=cx(cap_center[8]).a;
 return r.a>=z-dia&&r.b<=z+dia;
}
I radial_k_bracket(const P8& a,I existing,I k,I at,I Q,I cutP){
 std::array<M<0>,8>b;for(int j=0;j<8;j++)b[j]=M<0>(a[j]);
 RadialStable<M<0>,8> rr(b);
 const I B=rr.deriv(M<0>(at),M<0>(k)).c;
 I r=radial_stable_bracket(B,at,Q,cutP,existing);
 if(r.a>r.b)return r;
 const U dia=I::q(1,32).a,z=cx(cap_center[8]).a;
 const I L=point(z-dia),H=point(z+dia);
 if(r.a<L.a && rr.deriv(M<0>(L),M<0>(k)).c.b<0)r.a=L.a;
 if(r.b>H.b && rr.deriv(M<0>(H),M<0>(k)).c.a>0)r.b=H.b;
 return r;
}

template<class T> struct TDer {T f,g,H;};
// D_K at fixed new upper hazard expressed as convex univariate function with analytic derivative.
template<class T> TDer<T> last_score(const std::array<T,7>& pref,T r,T b,T K0){
 std::array<T,8>a{};std::copy_n(pref.begin(),7,a.begin());
 T A,Q(one),G,H;
 for(int j=0;j<7;j++){A=A+a[j];Q=Q*(T(one)-a[j]);}
 Q=inv(Q);
 for(int j=0;j<7;j++){
   auto z=rec(a,j,T(zero),r,true);
   G=G+a[j]*z.G;
   if(j)H=H+a[j]*z.H;
 }
 H=H+a[0]/r;
 const auto z=rec(a,7,T(zero),r,true);
 const T C0=(T(one)+r)*Q,C=C0*(T(one)+H+z.H);
 const T U=T(one)+r+A,L=H+U*z.H+K0*z.G;
 const T u=inv(T(one)-b);
 const T F0=C0*(T(one)+H)-U*H-K0*G;
 return {F0+b*(C*u-L-z.H*b),C*u*u-L-T(two)*z.H*b, C*u*u*u-z.H};
}

// For the positive prefix + top chart the pure top slope is increasing in b.
template<class T> struct TopData {
 T eta,h,Z,C0;
 TopData(const std::array<T,8>&a,T r):eta(),h(),Z(one),C0(one){
   T B(one),A,H;
   for(int j=0;j<7;j++){
     A=A+a[j];B=B*(T(one)-a[j]);
     if(j)H=H+a[j]*rec(a,j,T(zero),r,true).H;
   }
   H=H+a[0]/r;
   const auto z=rec(a,7,T(zero),r,true);
   h=z.H;Z=z.G;
   C0=(T(one)+r)*inv(B)*(T(one)+H+h);
   eta=H+(T(one)+r+A)*h;
 }
 T grad(T b,T K0)const{
   T t=inv(T(one)-b);
   return C0*t*t-eta-K0*Z-T(two)*h*b;
 }
};

// Every successful contraction is an outward enclosure of an actual zero.
bool contract_top(P8& box,I rr,I k){
 std::array<M<0>,8>a;for(int j=0;j<8;j++)a[j]=M<0>(box[j]);
 const TopData<M<0>> z(a,M<0>(rr));
 auto sign=[&](U t){return z.grad(M<0>(point(t)),M<0>(k)).c;};
 const I b=box[7];
 if(sign(b.a).a>0||sign(b.b).b<0)return false;
 U l=b.a,h=b.b;
 for(int i=0;i<8&&h-l>1;i++){const U m=l+(h-l)/2;if(sign(m).b<0)l=m;else h=m;}
 const U lt=l;
 l=b.a;h=b.b;
 for(int i=0;i<8&&h-l>1;i++){const U m=l+(h-l)/2;if(sign(m).a>0)h=m;else l=m;}
 box[7]=I(lt,h);
 return true;
}

bool shifted_slope_first(const P8& b,I rr,I k){
 // Differentiate at fixed R=r+a1; unphysical rectangles are not tested.
 const I R=rr+b[0];
 if((R-hi(b[0])).a<=0)return false;
 std::array<M<1>,8> a;
 for(int j=0;j<8;j++)a[j]=M<1>(b[j]);
 auto at=[&](I u,I v){
   a[0]=M<1>(u);a[0].d[0]=one;
   a[7]=M<1>(v);
   M<1> r(R-u);r.d[0]=-one;
   return score(a,r,M<1>(k)).d[0];
 };
 return at(lo(b[0]),lo(b[7])).a>0||at(hi(b[0]),hi(b[7])).b<0;
}
int stationary(P8 a,I r,I at,I Q,I pole,bool fine){
 I k(I(4).a,K.b);
 for(int it=0;it<2;++it){
  r=radial_k_bracket(a,r,k,at,Q,pole);
  if(r.a>r.b)return 1;
  if(!contract_top(a,r,k))return 1;
  if(get_capture(a,r))return 2;
 }
 if(shifted_slope_first(a,r,k))return 1;
 if(fine){
   P9 z;std::copy_n(a.begin(),8,z.begin());z[8]=r;
   I v=lower_cap(z);k.a=std::max(k.a,v.a);
   r=radial_k_bracket(a,r,k,at,Q,pole);
   if(r.a>r.b||!contract_top(a,r,k))return 1;
   if(get_capture(a,r))return 2;
 }
 std::array<M<8>,8>x;
 for(int j=0;j<8;j++){x[j]=M<8>(a[j]);x[j].d[j]=one;}
 auto f=score(x,M<8>(r),M<8>(k));
 for(I g:f.d)if(g.a>0||g.b<0)return 1;
 return 0;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 int sel=argv[1][0]-'0';if(sel<5||sel>6||argv[1][1])return 2;
 const int lows[]={45,62,70,83,90,248,265},highs[]={62,70,83,90,114,265,300};
 const I mn = I::q(9,1250),mx=I::q(highs[sel],1000);
 P8 a;
 for(auto& t:a)t=I(mn.a,mx.b);
 a[7].a=I::q(lows[sel],1000).a;
 auto v=std::vector<std::pair<P8,int>>{{a,0}};
 Counts ct;
 while(!v.empty()){
  auto [b,d]=v.back();v.pop_back();
  I A;
  if(!tight(b,A)||!gap_tight(b,A)){ct.geo++;continue;}
  I Q=QloSharp(b,A);
  if(Q.a>=(K+one).b){ct.act++;continue;}
  I rl=maximum(dlo(Q,A),lo(I::q(3,20)*lo(A)*lo(A)));
  if(rl.a>RHI.b){ct.act++;continue;}
  I rr(rl.a,RHI.b);
  if(cheap(b,A,Q,rr)){ct.sl++;continue;}
  // Safe cheap value-secant stationarity-independent projection.
  U width=0;for(I t:b)width=std::max(width,t.b-t.a);
  if(width<S/10)try{
   I at=cx(cap_center[8]);
   if(width<=S/200)at=guess(b);
   at=maximum(at,lo(rr));
   I pt=cut(b);
   if(stable_first(b,Q,at)){ct.lin++;continue;}
   if(m2_proof(b,at,pt)){ct.quad++;continue;}
   if(width<S/20){
    int t=stationary(b,rr,at,Q,simple_upper_cut(b),width<S/650);
    if(t==1){ct.rad++;continue;}if(t==2){ct.local++;continue;}
   }
  }catch(const std::overflow_error&){}catch(const std::domain_error&){}
  if(ct.split>=1000000||d>=80){std::cerr<<"unresolved "<<sel<<" "<<ct.split<<" "<<ct.depth<<std::endl;return 1;}
  int j=0;for(int k=1;k<8;k++)if(Int(b[k].b-b[k].a)*(k==7?2:1)>Int(b[j].b-b[j].a)*(j==7?2:1))j=k;
  const U l=b[j].a,h=b[j].b,m=l+(h-l)/2;
  if(!(l<m&&m<h))throw std::logic_error("poor partition");
  auto c=b;b[j]=I(l,m);c[j]=I(m,h);
  v.push_back({b,d+1});v.push_back({c,d+1});ct.split++;ct.depth=std::max(ct.depth,d);
  if(ct.split%2000==0)std::cerr<<"progress "<<sel<<" "<<ct.geo<<","<<ct.act<<","<<ct.sl<<","<<ct.lin<<","<<ct.quad<<","<<ct.rad<<","<<ct.local<<","<<ct.split<<","<<ct.depth<<std::endl;
 }
 if(ct.geo+ct.act+ct.sl+ct.lin+ct.quad+ct.rad+ct.local!=ct.split+1)throw std::logic_error("leaves");
 const U expected[2][9]={{89,0,10,0,277,4965,0,5340,23},{165,0,12,0,9,1504,0,1689,23}};
 const U seen[9]={ct.geo,ct.act,ct.sl,ct.lin,ct.quad,ct.rad,ct.local,ct.split,ct.depth};
 for(int k=0;k<9;k++)if(seen[k]!=expected[sel-5][k])throw std::logic_error("deterministic counts");
 std::cout<<"PASS "<<sel<<" "<<ct.geo<<","<<ct.act<<","<<ct.sl<<","<<ct.lin<<","<<ct.quad<<","<<ct.rad<<","<<ct.local<<","<<ct.split<<","<<ct.depth<<std::endl;
}
