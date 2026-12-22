// Nine seller costs, true equal-profit diagonal: closed exterior cover by
// direct value positivity of D_Kw on nine-dimensional boxes.
// See README.md for the statement, lemmas and inherited dependencies.
//
// Every proof decision is signed dyadic integer arithmetic on the grid 2^-42
// with outward rounding (GCC/Clang __int128).  Floating point is used only to
// choose which coordinate to bisect and whether to revisit a contracted box.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Int=__int128;
using U=std::int64_t;
static_assert((Int(-1)>>1)==Int(-1),"arithmetic right shift required");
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
static inline U flr(Int x){return widen(x>>42);}              // floor(x/2^42)
static inline U cel(Int x){return widen((x+Int(S-1))>>42);}   // ceil(x/2^42)
inline I operator*(I a,I b){ // sign cases; exact product range, then outward
 Int l,h;
 if(a.a>=0){
  if(b.a>=0){l=Int(a.a)*b.a;h=Int(a.b)*b.b;}
  else if(b.b<=0){l=Int(a.b)*b.a;h=Int(a.a)*b.b;}
  else{l=Int(a.b)*b.a;h=Int(a.b)*b.b;}
 }else if(a.b<=0){
  if(b.a>=0){l=Int(a.a)*b.b;h=Int(a.b)*b.a;}
  else if(b.b<=0){l=Int(a.b)*b.b;h=Int(a.a)*b.a;}
  else{l=Int(a.a)*b.b;h=Int(a.a)*b.a;}
 }else{
  if(b.a>=0){l=Int(a.a)*b.b;h=Int(a.b)*b.b;}
  else if(b.b<=0){l=Int(a.b)*b.a;h=Int(a.a)*b.a;}
  else{l=std::min(Int(a.a)*b.b,Int(a.b)*b.a);h=std::max(Int(a.a)*b.a,Int(a.b)*b.b);}
 }
 return I(flr(l),cel(h));
}
I inv(I x){if(x.a<=0)throw std::domain_error("nonpositive reciprocal");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I cx(I a){return point(a.a+(a.b-a.a)/2);}
I dx(I a){return point((a.b-a.a+1)/2);}
const I zero(0),one(1),two(2);
// Exact published witness comparison odds K_w,9.
I K=I::q(44814591370690667LL,10000000000000000LL);

// ---- degree-two Taylor models on [-1,1]^N (audited eight-cost algebra) ----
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


// ---- signed-residual form of D_K (STABLE_RADIAL_PAIR.md), value only ----
template<class T> struct Residual{
 const std::array<T,8>&a; std::array<T,9> p,J,V,s,w;
 explicit Residual(const std::array<T,8>&aa):a(aa),p{},J{},V{},s{},w{}{
  T P_(one);
  for(int i=0;i<8;++i){p[i+1]=p[i]+a[i];V[i+1]=V[i]+a[i]*J[i];J[i+1]=J[i]+a[i]*P_;P_=P_*(T(one)-a[i]);}
  for(int i=7;i>=0;--i){s[i]=(s[i+1]+a[i])/(T(one)-a[i]);w[i]=w[i+1]+a[i]*s[i];}
 }
 T eval(int i,T t,const T&r,const T&kp,bool rootchild)const{
  const T ib=inv(r+p[i]+t);
  T P_(one), n=w[i]-kp*V[i]-(s[i]+kp*J[i])*t;
  for(int j=i-1;j>=0;--j){
   if(rootchild&&j==i-1){P_=P_*(T(one)-a[j]);continue;}
   const T u=a[j]*P_*(T(one)-t);
   n=n+(a[j]-u)*eval(j,u,r,kp,false);
   P_=P_*(T(one)-a[j]);
  }
  return n*ib;
 }
 T D(const T&r,const I&k)const{
  const T Q=T(one)+s[0], kv(k), kp=T(one)+kv;
  T f=(T(one)+r)*Q+(s[0]-kv)*p[8];
  for(int i=0;i<8;++i)f=f+a[i]*eval(i,T(zero),r,kp,true);
  return f;
 }
};

// ---- ellipsoid contraction (README, Lemma 2) ----
U isqrt_up(Int v){ // smallest u with u*u >= v
 if(v<=0)return 0; U l=0,u=U(1)<<52; if(Int(u)*u<v)throw std::overflow_error("sqrt");
 while(u-l>1){U m=l+(u-l)/2; if(Int(m)*m<v)l=m;else u=m;} return u; }
// p<=0 on the cube implies x in the returned box. false: empty set.
template<int N> bool ellipsoid(const P<N>&p,std::array<I,N>&box){
 for(int i=0;i<N;++i)box[i]=I(-S,S);
 std::array<I,N> g=p.d; I v=lo(p.v)-p.g;
 std::array<std::array<I,N>,N> H{},L{},Li{}; int k=0;
 for(int i=0;i<N;++i)for(int j=i;j<N;++j,++k){ if(i==j)H[i][i]=two*p.h[k]; else H[i][j]=H[j][i]=p.h[k]; }
 for(int i=0;i<N;++i){
   I corr; for(int j=0;j<N;++j){I x=H[i][j];U m=x.a+(x.b-x.a)/2;corr=corr+point(std::max(m-x.a,x.b-m));H[i][j]=point(m);}
   I x=g[i];U m=x.a+(x.b-x.a)/2; v=v-point(std::max(m-x.a,x.b-m)); g[i]=point(m); H[i][i]=H[i][i]-corr;
 }
 std::array<I,N> D;
 for(int i=0;i<N;++i){
   D[i]=H[i][i]; if(D[i].a<=S/1000)return true;
   v=v-g[i]*g[i]/(two*D[i]);
   for(int j=i+1;j<N;++j){ L[j][i]=H[j][i]/D[i]; g[j]=g[j]-L[j][i]*g[i]; for(int k=i+1;k<N;++k)H[j][k]=H[j][k]-L[j][i]*H[i][k]; }
 }
 if(v.a>0)return false;
 std::array<I,N> xs;
 for(int i=N-1;i>=0;--i){I t=-g[i]/D[i]; for(int k=i+1;k<N;++k)t=t-L[k][i]*xs[k]; xs[i]=t;}
 for(int i=0;i<N;++i){Li[i][i]=one; for(int k=i+1;k<N;++k){I t; for(int m=i;m<k;++m)t=t-L[k][m]*Li[m][i]; Li[k][i]=t;}}
 for(int i=0;i<N;++i){
   I inv_ii; for(int k=i;k<N;++k)inv_ii=inv_ii+Li[k][i]*Li[k][i]/D[k];
   const I rr2=hi(two*(-lo(v))*hi(inv_ii));
   const U rho=isqrt_up(Int(rr2.b)*S);
   const Int a=Int(xs[i].a)-rho,b=Int(xs[i].b)+rho;
   if(a>S||b<-S)return false;
   box[i]=I(U(std::max<Int>(a,-S)),U(std::min<Int>(b,S)));
 }
 return true;
}

using P9=std::array<I,9>;
// Dyadic midpoint of the published capture theorem's reference coordinates.
const std::array<I,9> cap_center{I::q(41180361674201526LL,1000000000000000000LL), I::q(51168171183488069LL,1000000000000000000LL), I::q(59139445527946961LL,1000000000000000000LL), I::q(65153658880152121LL,1000000000000000000LL), I::q(69786544369037757LL,1000000000000000000LL), I::q(73562307535173829LL,1000000000000000000LL), I::q(76851589573854511LL,1000000000000000000LL), I::q(79919282997401892LL,1000000000000000000LL), I::q(87888242313825454LL,1000000000000000000LL)};

// local-capture-wide theorem: cube of radius exactly 1/32 around cap_center.
bool in_capture(const P9&b){
 const U rad=S/32;
 for(int j=0;j<9;j++){const U z=cx(cap_center[j]).a;if(b[j].a<z-rad||b[j].b>z+rad)return false;}
 return true;
}
// Necessary conditions of every global minimizing diagonal that are used:
// a_1<=...<=a_8, 9/25<=A<=79/100.  Returns false if the box holds no candidate.
bool clip(P9&b){
 const U Alo=I::q(9,25).a,Ahi=I::q(79,100).b;
 for(int it=0;it<2;it++){
  for(int j=1;j<8;j++)b[j].a=std::max(b[j].a,b[j-1].a);
  for(int j=6;j>=0;j--)b[j].b=std::min(b[j].b,b[j+1].b);
  for(int j=0;j<8;j++)if(b[j].a>b[j].b)return false;
  for(int j=0;j<8;j++){
   Int nl=0,nu=0;for(int k=0;k<8;k++)if(k!=j){nl+=b[k].a;nu+=b[k].b;}
   const Int l=std::max<Int>(b[j].a,Int(Alo)-nu),h=std::min<Int>(b[j].b,Int(Ahi)-nl);
   if(l>h)return false;
   b[j].a=U(l);b[j].b=U(h);
  }
 }
 return true;
}
std::array<P<9>,9> variables(const P9&b){
 std::array<P<9>,9> x;for(int j=0;j<9;j++)x[j]=P<9>::var(cx(b[j]),dx(b[j]),j);return x;
}
P<9> model(const P9&b){
 const auto x=variables(b);
 std::array<P<9>,8> a;for(int j=0;j<8;j++)a[j]=x[j];
 Residual<P<9>> z(a);
 return z.D(x[8],K);
}
void print_box(const P9&b){for(const I&t:b)std::cout<<' '<<t.a<<' '<<t.b;}

// Test hooks (test_exact.py).  They print exact grid integers.
int hook_model(){
 P9 b;for(int j=0;j<9;j++){U l,h;if(!(std::cin>>l>>h))return 2;b[j]=I(l,h);}
 const P<9> f=model(b);
 for(const I&t:b)std::cout<<cx(t).a<<' '<<dx(t).a<<'\n';
 std::cout<<f.v.a<<' '<<f.v.b<<' '<<f.g.b<<'\n';
 for(const I&t:f.d)std::cout<<t.a<<' '<<t.b<<'\n';
 for(const I&t:f.h)std::cout<<t.a<<' '<<t.b<<'\n';
 return 0;
}
int hook_poly(){ // reads v.lo v.hi g, 9 d pairs, 45 h pairs
 P<9> p;U a,b,g;std::cin>>a>>b>>g;p.v=I(a,b);p.g=point(g);
 for(I&t:p.d){std::cin>>a>>b;t=I(a,b);} for(I&t:p.h){std::cin>>a>>b;t=I(a,b);}
 if(!std::cin)return 2;
 p.norms();
 std::array<I,9> box;
 const bool pos_=positive_poly(p,true);
 const bool nonempty=ellipsoid<9>(p,box);
 std::cout<<pos_<<' '<<nonempty;for(const I&t:box)std::cout<<' '<<t.a<<' '<<t.b;std::cout<<'\n';
 return 0;
}

int main(int argc,char**argv){
 std::ios::sync_with_stdio(false);
 if(argc==2&&std::string(argv[1])=="model")return hook_model();
 if(argc==2&&std::string(argv[1])=="poly")return hook_poly();
 if(argc<3){std::cerr<<"usage: lo hi (units 1/10000) [--no-capture] [--cap N] [--sample M] [--max-split M]\n";return 2;}
 const long lo_=std::stol(argv[1]),hi_=std::stol(argv[2]);
 if(!(0<=lo_&&lo_<hi_&&hi_<=3000))return 2;
 bool capture=true;long sample=0,max_split=3000000;
 for(int i=3;i<argc;i++){
  const std::string s=argv[i];
  if(s=="--no-capture")capture=false;                       // negative control
  else if(s=="--cap"&&i+1<argc)K=I::q(std::stoll(argv[++i]),10000); // negative control
  else if(s=="--sample"&&i+1<argc)sample=std::stol(argv[++i]);
  else if(s=="--max-split"&&i+1<argc)max_split=std::stol(argv[++i]);
  else return 2;
 }
 P9 start;
 for(int j=0;j<8;j++)start[j]=I(0,I::q(hi_,10000).b);
 start[7].a=I::q(lo_,10000).a;                              // closed outward slab of a_8
 start[8]=I(I::q(1,50).a,I::q(113,500).b);                  // r
 std::vector<std::pair<P9,int>> todo{{start,0}};
 long geo=0,value=0,cap=0,split=0,contracted=0;int depth=0;
 const auto t0=std::chrono::steady_clock::now();
 while(!todo.empty()){
  auto [b,d]=todo.back();todo.pop_back();
  if(!clip(b)){geo++;continue;}
  if(capture&&in_capture(b)){cap++;continue;}
  U width=0;for(const I&t:b)width=std::max(width,t.b-t.a);
  double key[9];for(int j=0;j<9;j++)key[j]=double(b[j].b-b[j].a);
  if(width<S/12)try{
   const P<9> f=model(b);
   std::array<I,9> cube;
   const P9 before=b;
   bool excluded=positive_poly(f,true)||!ellipsoid<9>(f,cube);
   bool again=false;
   if(!excluded){
    P9 nb=b;
    for(int j=0;j<9;j++){
     const I q=cx(b[j])+dx(b[j])*cube[j];                   // image of the cube box
     const U l=std::max(b[j].a,q.a),h=std::min(b[j].b,q.b);
     if(l>h){excluded=true;break;}
     if(double(h-l)<0.8*double(b[j].b-b[j].a))again=true;
     nb[j]=I(l,h);
    }
    if(!excluded)b=nb;
   }
   if(excluded){
    value++;
    if(sample&&value%sample==0){std::cout<<"LEAF";print_box(before);std::cout<<'\n';}
    continue;
   }
   if(again){contracted++;todo.push_back({b,d+1});continue;}
   double sc[9]={0};int k=0;                                // heuristic only
   for(int i=0;i<9;i++)for(int j=i;j<9;j++,k++){
    const double m=std::max(std::abs(double(f.h[k].a)),std::abs(double(f.h[k].b)));sc[i]+=m;sc[j]+=m;}
   for(int j=0;j<9;j++)key[j]=sc[j];
  }catch(const std::overflow_error&){}catch(const std::domain_error&){} // no deduction; split
  int j=-1;for(int k=0;k<9;k++)if(b[k].b-b[k].a>1&&(j<0||key[k]>key[j]))j=k;
  if(j<0||split>=max_split||d>=300){
   std::cout<<"UNRESOLVED split "<<split<<" depth "<<d<<" box";print_box(b);std::cout<<std::endl;return 1;}
  const U l=b[j].a,h=b[j].b,m=l+(h-l)/2;
  if(!(l<m&&m<h))throw std::logic_error("no partition");
  auto c=b;b[j]=I(l,m);c[j]=I(m,h);                         // both closed children
  todo.push_back({b,d+1});todo.push_back({c,d+1});split++;depth=std::max(depth,d+1);
  if(split%5000==0)std::cerr<<"progress split "<<split<<" sec "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()<<std::endl;
 }
 if(geo+value+cap!=split+1)throw std::logic_error("leaf accounting");
 std::cout<<"PASS "<<lo_<<' '<<hi_<<" geometry "<<geo<<" value "<<value<<" capture "<<cap<<" contractions "<<contracted<<" splits "<<split<<" depth "<<depth<<std::endl;
}
