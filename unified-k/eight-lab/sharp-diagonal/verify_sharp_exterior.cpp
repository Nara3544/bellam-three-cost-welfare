// Exact sharp-cap exterior capture or exclusion for the true diagonal family.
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

static bool use_skip=false;
static bool use_tight=false;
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
      if(use_skip&&at_left&&k==j-1){pr=pr*(T(one)-a[k]);continue;}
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
 const I rmin=use_tight?I::q(1,50):I::q(19,1000),den=K+one-lo(q);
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

const std::array<I,8> sharp_c{
 I::q(4760680601235337LL,100000000000000000LL), I::q(5984306365801384LL,100000000000000000LL),
 I::q(6920035735860930LL,100000000000000000LL), I::q(7606150911247396LL,100000000000000000LL),
 I::q(8134556283793388LL,100000000000000000LL), I::q(8576519534704256LL,100000000000000000LL),
 I::q(8980632879611126LL,100000000000000000LL), 
 (one-I::q(91667995119086908LL,100000000000000000LL))/I::q(91667995119086908LL,100000000000000000LL)};

static I center(int j){return cx(sharp_c[j]);}
bool captured(const P7& a,I rr,U R){
 const I cc(I::q(204903,45097).a,K.b);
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

struct State{P7 p;int j;};

void run(int branch){
 use_skip=branch==1||branch==2||branch>=4;
 use_tight=branch==2;
 const U capture=branch>=4?I::q(1,28).a:0;
 const bool high=branch==1 || branch>=3;
 const U cap=330000;
 const I minA=use_tight?I::q(7,20):I::q(177,512),maxA=use_tight?I::q(39,50):I::q(403,512),minU=I::q(177,20480),maxA7=I::q(3,10);
 const I maxR=use_tight?I::q(23,100):I::q(15,64), rcen=I::q(833,9167);
 P7 uni;
 for(int j=0;j<7;++j)uni[j]=I(minU.a,maxA7.b);
 if(branch==0){
  uni[6].a=I::q(177,3584).a;uni[6].b=I::q(87,1000).b;
 }else if(branch==1){
  uni[6].a=I::q(21,200).a;uni[6].b=I::q(17,100).b;
 }else if(branch==2){
  uni[6].a=I::q(7,50).a;
 }else if(branch==3){
  uni[6].a=I::q(1,10).a;uni[6].b=I::q(21,200).b;
 }else if(branch==4){
  uni[6].a=I::q(97,1000).a;uni[6].b=I::q(1,10).b;
 }else if(branch==5){
  uni[6].a=I::q(92,1000).a;uni[6].b=I::q(97,1000).b;
 }else if(branch==6){
  uni[6].a=I::q(87,1000).a;uni[6].b=I::q(88,1000).b;
 }else throw std::invalid_argument("branch");
 std::vector<State> s{{uni,0}};
 U out=0,lin=0,quad=0,hs=0,grab=0,splits=0,depth=0;
 while(!s.empty()){
  if(splits>=cap)throw std::runtime_error("global split cap reached");
  auto state=s.back();s.pop_back();P7 a=state.p;
  const int d=state.j;depth=std::max(depth,U(d));I A;
  for(int j=1;j<7;++j)a[j].a=std::max(a[j].a,a[j-1].a);
  for(int j=5;j>=0;--j)a[j].b=std::min(a[j].b,a[j+1].b);
  bool ok=true;for(auto x:a){if(x.a>x.b){ok=false;break;}A=A+x;}
  if(!ok||A.a>maxA.b||A.b<minA.a||(A-I(40)*a[0]).a>0){++out;continue;}
  A=I(std::max(A.a,minA.a),std::min(A.b,maxA.b));
  if(high){
  // Use separately proved necessary constraints of global stationary candidates.
  const I a6=a[5],a7=a[6];
  if((a7-a6-I(3)*a6*a6).a>0 || (a7-a6-a6*a6/I(37)).b<0){++out;continue;}
  const I iso=a[0]+a[1]+a[2]+a[3]+a[4];
  if((A/I(8)-iso).a>0){++out;continue;}
  I SS;for(I x:a)SS=SS+x*x;
  if((SS-A*A*I::q(11,28)).a>0 || (SS-A*A/I(7)-I::q(13,200)).a>0){++out;continue;}
  // Uniform candidate lower bound on a6 from v−u<3u². One can solve
  // this monotone inequality exactly at the rectangle endpoints.
  U ul=a6.a,ur=a6.b;
  for(int k=0;k<5 && ur-ul>1;++k){
    U m=ul+(ur-ul)/2;I z=point(m);
    if((lo(a7)-z-I(3)*z*z).a>=0)ul=m;
    else ur=m;
  }
  a[5].a=ul;
  const I vl=lo(a[5])+lo(a[5])*lo(a[5])/I(37),vh=hi(a[5])+I(3)*hi(a[5])*hi(a[5]);
  a[6].a=std::max(a[6].a,vl.a);a[6].b=std::min(a[6].b,vh.b);
  if(a[6].a>a[6].b){++out;continue;}
  }
  I Q=qlo7(a,A);
  // If even the lower Q meets the upper bound K+1, d-Kr
  // stays positive: at Q >= K+1 this follows from Q-1>A.
  if(Q.a>=(K+one).b){++out;continue;}
  I rlo=dlo(Q,A);
  if(high)rlo=maximum(rlo,lo(I::q(3,20)*lo(A)*lo(A)));
  if(rlo.a>maxR.b){++out;continue;}
  I rr(rlo.a,maxR.b);
  if(cheap(a,A,Q,rr)){++hs;continue;}
  if(capture)try {if(captured(a,rr,capture)){++grab;continue;}} catch (const std::overflow_error&) {} catch (const std::domain_error&) {}
  U largest=0;for(I x:a)largest=std::max(largest,x.b-x.a);
  if(largest<=U(S)/8){
   I at=rcen;
   if(largest<U(S)/25)try{at=guess(a);}catch(const std::overflow_error&){}catch(const std::domain_error&){}
   if(at.a<rr.a)at=lo(rr);
   if(at.a<=0)throw std::runtime_error("nonpositive anchor");
   try{
    if(first_order<7>(a,Q,at)){++lin;continue;}
    if(check_tight_radius<7>(a,at)){++quad;continue;}
   }catch(const std::overflow_error&){}catch(const std::domain_error&){}
  }
  int j=0; auto weight=[&](int j){return Int(a[j].b-a[j].a)*(j==6?2:1);};
  for(int k=1;k<7;++k)if(weight(k)>weight(j))j=k;
  U l=a[j].a,h=a[j].b,m=l+(h-l)/2;
  if(m<=l||m>=h||d>=90)throw std::runtime_error("unresolved mesh");
  ++splits;
  a[j]=I(m,h);s.push_back({a,d+1});a[j]=I(l,m);s.push_back({a,d+1});
 }
 if(out+hs+lin+quad+grab!=splits+1)throw std::runtime_error("binary coverage count");
 const U expected[7][7]={
  {99,0,1,21440,0,21539,37},
  {109,0,1,27580,0,27689,29},
  {712,165,6,25450,0,26332,31},
  {5,0,0,11181,0,11185,26},
  {3,0,0,7686,3174,10862,23},
  {6,0,0,8576,6899,15480,23},
  {7,0,0,1944,1476,3426,19}};
 const U seen[7]={out,hs,lin,quad,grab,splits,depth};
 for(int k=0;k<7;++k)if(seen[k]!=expected[branch][k])
    throw std::runtime_error("unexpected deterministic sharp exterior count");

 std::cout<<"PASS branch "<<branch<<" "<<"; geometric/activation "<<out<<", scalar "<<hs
          <<", first-order "<<lin<<", Taylor "<<quad<<", captured "<<grab<<", splits "<<splits<<", depth "<<depth<<std::endl;
}

int main(int argc,char**argv){
 if(argc!=2)return 2;
 const int branch=argv[1][0]-'0';
 if(branch<0||branch>6||argv[1][1])return 2;
 run(branch);
}
