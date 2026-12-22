// Directed cover of the order-dual bound for j=2 (README.md).
// Outer coordinates: s, om (w=om*s), la (q=exp(-la)), mu (m=m_low+mu), th (t=th^-2).
// Path coordinates per stage: pi=-log(P)/la, pi', eta=Y/(1-s).
// IEEE binary64, round to nearest; every interval operation is padded outward.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <string>
#include <chrono>
#include <random>
#include <stdexcept>
using std::vector; using std::array; using std::max; using std::min;
struct Bad{};
static constexpr double EPS=4.5e-16,TINY=1e-290,INF=INFINITY;
struct I{double l,h; I(double x=0):l(x),h(x){} I(double a,double b):l(a),h(b){}};
static inline I pad(double l,double h){return I(l-std::fabs(l)*EPS-TINY,h+std::fabs(h)*EPS+TINY);}
static inline I operator+(I a,I b){return pad(a.l+b.l,a.h+b.h);}
static inline I operator-(I a,I b){return pad(a.l-b.h,a.h-b.l);}
static inline I operator-(I a){return I(-a.h,-a.l);}
static inline I operator*(I a,I b){double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
 return pad(min(min(p,q),min(r,s)),max(max(p,q),max(r,s)));}
static inline I sq(I a){double p=a.l*a.l,q=a.h*a.h;return (a.l<=0&&a.h>=0)?pad(0,max(p,q)):pad(min(p,q),max(p,q));}
// The range guard keeps every later product finite, so no infinity or NaN can arise.
static inline I inv(I a){if(!(a.l>1e-12&&a.h<1e12))throw Bad();return pad(1/a.h,1/a.l);}
static I iexp(I x){ // |x|<=8: Taylor of x/64 with Lagrange remainder, six squarings
 if(!(x.l>=-8&&x.h<=8))throw Bad();
 auto one=[](double x){I z=I(x)*I(1.0/64),s(1);
  for(int k=10;k>=1;k--)s=I(1)+s*z*inv(I(k));
  double e=std::pow(0.125000001,11)/3.9e7*1.2;s=s+I(-e,e); // z^11/11! * exp(1/8)
  for(int k=0;k<6;k++)s=sq(s);return s;};
 I a=one(x.l),b=one(x.h);return I(a.l,b.h);}
// univariate jets: value, first and second derivative
struct J{I v,d,e; J(I v=I(0),I d=I(0),I e=I(0)):v(v),d(d),e(e){} J(double x):v(x),d(0),e(0){}};
static inline const J& fin(const J&z){for(double x:{z.v.l,z.v.h,z.d.l,z.d.h,z.e.l,z.e.h})if(!(std::fabs(x)<1e100))throw Bad();return z;}
static inline J operator+(J a,J b){return J(a.v+b.v,a.d+b.d,a.e+b.e);}
static inline J operator-(J a,J b){return J(a.v-b.v,a.d-b.d,a.e-b.e);}
static inline J operator*(J a,J b){return J(a.v*b.v,a.d*b.v+a.v*b.d,a.e*b.v-I(2)*a.d*b.d+a.v*b.e);}
static inline J sq(J a){return J(sq(a.v),I(2)*a.v*a.d,I(2)*(sq(a.d)+a.v*a.e));}
static inline J inv(J a){I b=inv(a.v),b2=sq(b);return J(b,-(a.d*b2),I(2)*sq(a.d)*b2*b-a.e*b2);}
static inline J iexp(J a){I b=iexp(a.v);return J(b,a.d*b,(a.e+sq(a.d))*b);}
static double T=4.48146;static I IT;static int N=6;static double TCAPNUM=448146;
// reward = a(pi,pi') * G_i + nu*a*y ;  returns G_i + nu*y
template<class X> static X Gfun(int i,X s,X om,X la,X mu,X th,X pi,X et,double nu,X TT){
 X one(1.0),Y1=one-s,w=om*s,A=one-om,q=iexp(X(0.0)-la),y=Y1*et;
 X P=iexp(X(0.0)-la*pi);
 X m=iexp(la)-one+w-Y1*X(double(N))*(one-iexp(X(0.0)-la*X(inv(I(N)))))+mu;
 X Py=P*y,U=one-Py,H=U-w;
 X S(0.0); if(i>0)S=Y1*X(double(i))*(one-iexp(X(0.0)-la*pi*X(inv(I(i)))));
 X num=TT*(one-y+S-w)-m+X(2.0)*TT*w*(TT*A*U*inv(m)*sq(th)-one)*(one-th);
 return q*y*num*inv(H)+X(nu)*y;}
typedef array<I,5> Box;               // s, om, la, mu, th
struct Grid{int n,ny;vector<double>p,e;
 Grid(int n,int ny):n(n),ny(ny),p(n+1),e(ny+1){for(int k=0;k<=n;k++)p[k]=std::pow(double(k)/n,1.3);p[n]=1;
  for(int k=0;k<=ny;k++)e[k]=1-std::pow(double(ny-k)/ny,1.5);e[0]=0;e[ny]=1;}};   // both ascending
static I Rlow(const Box&b){ // R(o)=(1-s)N(1-q^{1/N})-mu
 return (I(1)-b[0])*I(N)*(I(1)-iexp(-(b[2]*inv(I(N)))))-b[3];}
static I mfun(const Box&b){return iexp(b[2])-I(1)+b[1]*b[0]-(I(1)-b[0])*I(N)*(I(1)-iexp(-(b[2]*inv(I(N)))))+b[3];}
static double QMIN_NUM=69,QMIN_DEN=200;
static bool inadmissible(const Box&b){
 I qi=iexp(-b[2]),C=iexp(b[2]),R=Rlow(b),m=mfun(b),sw=b[0]*(I(1)-b[1]);
 I qlim=I(QMIN_NUM)*inv(I(QMIN_DEN));
 if((qi*(I(1)-b[1])).h<=qlim.l)return true;
 if((C*IT).h<(IT+I(1)).l)return true;
 if(((IT+I(1))*R).h<C.l)return true;
 if((IT*sw).h<=m.l)return true;
 if((IT*sw*sq(b[4])).h<m.l)return true;    // t<=T(s-w)/m
 return false;}
// remove closed end slices that contain no admissible point; false: nothing left
static bool shave(Box&b){
 for(int it=0;it<3;it++){bool ch=false;
  for(int k=0;k<5;k++)for(int side=0;side<2;side++)for(double f:{.5,.25,.125}){
   for(;;){double m=side?b[k].h-(b[k].h-b[k].l)*f:b[k].l+(b[k].h-b[k].l)*f;if(!(m>b[k].l&&m<b[k].h))break;
    Box c=b;if(side)c[k].l=m;else c[k].h=m;
    bool out=false;try{out=inadmissible(c);}catch(Bad&){}
    if(!out)break;if(side)b[k].h=m;else b[k].l=m;ch=true;}}
  if(!ch)break;}
 try{return !inadmissible(b);}catch(Bad&){return true;}}
// remainder tables. useOuter mask selects which outer coordinates contribute
static void remainder(const Box&b,const Grid&g,double nu,int mask,bool inner,vector<vector<float>>&rho){
 const int n=g.n,M=g.ny;auto up=[](double x){float f=float(x);return std::nextafterf(f,INFINITY);};
 rho.assign(N,{});array<double,5> h28;for(int k=0;k<5;k++){I d=I(b[k].h)-I(b[k].l);h28[k]=(sq(d)*I(.125)).h;}
 auto hh=[&](double a,double c){return (sq(I(c)-I(a))*I(.125)).h;};
 // interval E=exp(-la*(pi'-pi)), a=1-E, delta on cells
 auto cellE=[&](I pc,I pd){I dl=pd-pc;return std::make_pair(iexp(-(b[2]*dl)),dl);};
 vector<I> EE((n+1)*(n+1)),DD((n+1)*(n+1));
 for(int c=0;c<n;c++){I pc(g.p[c],g.p[c+1]);for(int d=c;d<=n;d++){I pd=d<n?I(g.p[d],g.p[d+1]):I(1);auto x=cellE(pc,pd);EE[c*(n+1)+d]=x.first;DD[c*(n+1)+d]=x.second;}}
 I la2=sq(b[2]);
 for(int i=0;i<N;i++){
  int nc=i==0?1:n,ne=i==0?1:M;
  auto&r=rho[i];r.assign(size_t(nc)*(n+1)*ne,0.f);
  for(int c=0;c<nc;c++)for(int e=0;e<ne;e++){
   I pc=i==0?I(0):I(g.p[c],g.p[c+1]),et=i==0?I(1):I(g.e[e],g.e[e+1]);
   auto jet=[&](int k){array<J,7>x;for(int z=0;z<5;z++)x[z]=J(b[z]);x[5]=J(pc);x[6]=J(et);x[k].d=I(1);
     return fin(Gfun<J>(i,x[0],x[1],x[2],x[3],x[4],x[5],x[6],nu,J(IT)));};
   double K=0,K2=0;I Gv;bool have=false;
   for(int k:{0,1,3,4})if((mask>>k&1)&&h28[k]>0){J z=jet(k);K+=h28[k]*max(0.,-z.e.l);K2+=h28[k]*max(0.,z.e.h);Gv=z.v;have=true;}
   J jp,jl;
   if(inner&&i>0){J z=jet(6);double q=hh(g.e[e],g.e[e+1]);K+=q*max(0.,-z.e.l);K2+=q*max(0.,z.e.h);jp=jet(5);Gv=jp.v;have=true;}
   bool dola=(mask>>2&1)&&h28[2]>0;if(dola){jl=jet(2);Gv=jl.v;have=true;}
   if(!have)Gv=jet(6).v;
   double hp=i==0?0:hh(g.p[c],g.p[c+1]);
   int d0=i==N-1?n:c,d1=i==N-1?n:n-1;
   for(int d=d0;d<=d1;d++){
    I E,dl;if(i==0){auto x=cellE(pc,d<n?I(g.p[d],g.p[d+1]):I(1));E=x.first;dl=x.second;}else{E=EE[c*(n+1)+d];dl=DD[c*(n+1)+d];}
    I a=I(1)-E;double R=max(0.,a.h)*K+max(0.,-a.l)*K2;
    if(inner){
     if(d<n)R+=hh(g.p[d],g.p[d+1])*max(0.,(la2*E*Gv).h);
     if(i>0)R+=hp*max(0.,(-(a*jp.e)+I(2)*b[2]*E*jp.d+la2*E*Gv).h);
    }
    if(dola)R+=h28[2]*max(0.,(-(a*jl.e)-I(2)*dl*E*jl.d+sq(dl)*E*Gv).h);
    if(!(R<1e3))throw Bad();
    r[(size_t(c)*(n+1)+d)*ne+e]=up(R*(1+1e-13)+1e-14);
   }}}}
// inflate to nodes: maximum over adjacent cells
static void nodes(const Grid&g,const vector<vector<float>>&rho,vector<vector<float>>&rn){
 const int n=g.n,M=g.ny;rn.assign(N,{});
 for(int i=0;i<N;i++){
  if(i==0){rn[0].assign(n+1,0.f);for(int d=0;d<n;d++)for(int v:{d,d+1})rn[0][v]=max(rn[0][v],rho[0][d]);continue;}
  auto&r=rn[i];r.assign(size_t(n+1)*(n+1)*(M+1),0.f);
  for(int c=0;c<n;c++)for(int d=(i==N-1?n:c);d<=(i==N-1?n:n-1);d++){
   const float*q=&rho[i][(size_t(c)*(n+1)+d)*M];
   for(int u:{c,c+1})for(int v:{d,min(d+1,n)}){float*o=&r[(size_t(u)*(n+1)+v)*(M+1)];
    for(int e=0;e<M;e++){o[e]=max(o[e],q[e]);o[e+1]=max(o[e+1],q[e]);}}}}}
static constexpr double PADV=1e-11;
// node dynamic program at a point o (Box of points). rn may be null (plain value).
static double dp(const Box&o,const Grid&g,double nu,const vector<vector<float>>*rn){
 const int n=g.n,M=g.ny;vector<double>V((n+1)*(M+1),-INF),Z((n+1)*(M+1));
 vector<I> E(n+1),Ei(n+1);for(int u=0;u<=n;u++){E[u]=iexp(-(o[2]*I(g.p[u])));Ei[u]=iexp(o[2]*I(g.p[u]));}
 for(int e=0;e<=M;e++)V[n*(M+1)+e]=0;
 for(int i=N-1;i>=1;i--){
  std::fill(Z.begin(),Z.end(),-INF);
  for(int u=0;u<=n;u++){
   double Gh[512],Gl[512];for(int e=0;e<=M;e++){I x=Gfun<I>(i,o[0],o[1],o[2],o[3],o[4],I(g.p[u]),I(g.e[e]),nu,IT);Gh[e]=x.h;Gl[e]=x.l;if(!(std::fabs(x.h)<1e3&&std::fabs(x.l)<1e3))throw Bad();}
   double*z=&Z[u*(M+1)];
   int v0=i==N-1?n:max(0,u-1);
   for(int v=v0;v<=n;v++){I a=I(1)-E[v]*Ei[u];const double*nx=&V[v*(M+1)];const float*r=rn?&(*rn)[i][(size_t(u)*(n+1)+v)*(M+1)]:nullptr;
    double ah=a.h,al=a.l;
    if(al>=0){ if(r)for(int e=0;e<=M;e++){double x=max(ah*Gh[e],al*Gh[e])+r[e]+nx[e];z[e]=x>z[e]?x:z[e];}
      else for(int e=0;e<=M;e++){double x=max(ah*Gh[e],al*Gh[e])+nx[e];z[e]=x>z[e]?x:z[e];}}
    else for(int e=0;e<=M;e++){double x=max(max(ah*Gh[e],al*Gh[e]),max(ah*Gl[e],al*Gl[e]))+(r?r[e]:0)+nx[e];z[e]=x>z[e]?x:z[e];}
   }
   for(int e=0;e<=M;e++){z[e]+=PADV;if(e)z[e]=max(z[e],z[e-1]);}
  }
  V.swap(Z);
 }
 I x=Gfun<I>(0,o[0],o[1],o[2],o[3],o[4],I(0),I(1),nu,IT);double best=-INF;
 for(int v=0;v<=n;v++){I a=(I(1)-E[v])*x;best=max(best,a.h+(rn?(*rn)[0][v]:0)+V[v*(M+1)+M]);}
 return best+PADV-(I(nu)*Rlow(o)).l;}
static double nuR_rem(const Box&b,double nu,int mask){ // -nu R is linear in s, mu; only la contributes
 if(!(mask>>2&1))return 0;I h=I(b[2].h)-I(b[2].l); // R_lala = -(1-s)/N exp(-la/N): -nu R convex, so no debit for nu>=0
 (void)h;if(nu<0)throw std::logic_error("nu");return 0;}
static Box corner(const Box&b,int c){Box o;for(int k=0;k<5;k++)o[k]=I((c>>k&1)?b[k].h:b[k].l);return o;}
static double choose_nu(const Box&b,const Grid&g){
 Box o;for(int k=0;k<5;k++)o[k]=I(b[k].l+(b[k].h-b[k].l)*.5);
 double lo=0,hi=8;const double gr=.3819660113;double x=lo+gr*(hi-lo),y=hi-gr*(hi-lo),fx=dp(o,g,x,0),fy=dp(o,g,y,0);
 for(int k=0;k<9;k++){if(fx<fy){hi=y;y=x;fy=fx;x=lo+gr*(hi-lo);fx=dp(o,g,x,0);}else{lo=x;x=y;fx=fy;y=hi-gr*(hi-lo);fy=dp(o,g,y,0);}}
 return std::round((fx<fy?x:y)*1024)/1024;}
static vector<Grid> LV;
struct Res{bool ok;int split;double bound;int level;};
static double TARGET=1;
static Res test(const Box&b){
 Res R{false,-1,INF,0};array<double,5> score;
 auto rel=[&](){ // fallback: relative widths
  double w[5]={(b[0].h-b[0].l)/b[0].h*2,(b[1].h-b[1].l)*2,(b[2].h-b[2].l)*1.5,(b[3].h-b[3].l)/(b[3].h+.1)*1.2,(b[4].h-b[4].l)};
  return int(std::max_element(w,w+5)-w);};
 try{
  if(b[0].l<=0||b[0].h/b[0].l>1.8){R.split=0;return R;}
  double nu=choose_nu(b,LV[0]);
  array<double,32> pv;double pm=-INF;int pc=0;
  int ncor=32;for(int c=0;c<ncor;c++){pv[c]=dp(corner(b,c),LV[0],nu,0);if(pv[c]>pm){pm=pv[c];pc=c;}}
  if(pm<TARGET-.001)for(size_t L=0;L<LV.size();L++){
   vector<vector<float>> rho,rn;remainder(b,LV[L],nu,31,true,rho);nodes(LV[L],rho,rn);
   double m=-INF;for(int c=0;c<ncor;c++){double x=dp(corner(b,c),LV[L],nu,&rn);if(!(std::fabs(x)<1e4))throw Bad();m=max(m,x);if(m>=TARGET&&L+1<LV.size()&&c>4)break;}
   R.bound=m;R.level=L;if(m<TARGET){R.ok=true;return R;}
   // is the inner grid the obstruction?
   remainder(b,LV[L],nu,0,true,rho);nodes(LV[L],rho,rn);double inn=dp(corner(b,pc),LV[L],nu,&rn);
   if(inn-pm<.35*(TARGET-pm))break;                 // outer remainder dominates
  }
  vector<vector<float>> rho,rn;
  for(int k=0;k<5;k++){double var=0;for(int c=0;c<32;c++)var=max(var,(pv[c]-pv[c^(1<<k)])*(pv[c]>pm-.03));
   double rm=0;if(b[k].h>b[k].l&&pm<TARGET+.05){remainder(b,LV[0],nu,1<<k,false,rho);nodes(LV[0],rho,rn);rm=dp(corner(b,pc),LV[0],nu,&rn)-pm;}
   score[k]=rm+(pm>TARGET-.01?var*.5:var*.02);}
  R.split=int(std::max_element(score.begin(),score.end())-score.begin());
  if(!(score[R.split]>1e-7))R.split=rel();
 }catch(Bad&){R.ok=false;R.split=rel();}
 return R;}
int main(int ac,char**av){
 int k=9,thr=4;long maxb=100000000;double secs=1e18;int part=-1,parts=1;bool point=false;Box start;double tcap=0;
 for(int i=1;i<ac;i++){std::string s=av[i];auto nx=[&]{return av[++i];};
  if(s=="--k")k=atoi(nx());else if(s=="--threads")thr=atoi(nx());else if(s=="--max")maxb=atol(nx());else if(s=="--secs")secs=atof(nx());
  else if(s=="--part"){part=atoi(nx());parts=atoi(nx());}else if(s=="--cap")tcap=atof(nx());
  else if(s=="--box"){point=true;for(int z=0;z<5;z++){double a=atof(nx()),c=atof(nx());start[z]=I(a,c);}}else return 2;}
 long num=k==9?448146:k==10?443300:k==11?439600:0;if(!num)return 2;if(tcap>0)num=std::lround(tcap*1e5);
 IT=I(double(num))*inv(I(100000));T=num/1e5;N=k-3;
 LV={Grid(20,12),Grid(40,24),Grid(72,44)};
 if(point){if(!shave(start)){puts("inadmissible");return 0;}double nu=choose_nu(start,LV[1]);printf("nu %.4f\n",nu);
  for(auto&g:LV){auto t0=std::chrono::steady_clock::now();vector<vector<float>> rho,rn;remainder(start,g,nu,31,true,rho);nodes(g,rho,rn);double m=-INF,p=-INF;for(int c=0;c<32;c++){p=max(p,dp(corner(start,c),g,nu,0));m=max(m,dp(corner(start,c),g,nu,&rn));}
   printf("n %d ny %d plain %.6f bound %.6f sec %.3f inadm %d\n",g.n,g.ny,p,m,std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(),inadmissible(start));}
  return 0;}
 // root: contains the relaxed admissible set (README)
 vector<std::pair<Box,int>> todo;
 {double e[]={.005,.009,.016,.028,.05,.09,.16,.28,.5,1.0};for(int z=0;z<9;z++){Box b;b[0]=I(e[z],e[z+1]);b[1]=I(0,.59);b[2]=I(.2,1.07);b[3]=I(0,4.5);b[4]=I(0,1);todo.push_back({b,0});}}
 if(part>=0){vector<std::pair<Box,int>> t2;for(size_t z=0;z<todo.size();z++)if(int(z)%parts==part)t2.push_back(todo[z]);todo=t2;}
 std::mutex mx;std::condition_variable cv;int busy=0;long geo=0,val=0,spl=0,lv[3]={0,0,0};int depth=0;double worst=0;bool stop=false,fail=false;
 auto t0=std::chrono::steady_clock::now();auto last=t0;
 auto run=[&]{std::unique_lock<std::mutex> lk(mx);for(;;){cv.wait(lk,[&]{return stop||!todo.empty()||busy==0;});
   if(stop||(todo.empty()&&busy==0)){cv.notify_all();return;}
   auto [b,d]=todo.back();todo.pop_back();busy++;lk.unlock();
   bool in=!shave(b);
   Res r{false,-1,0,0};if(!in)r=test(b);
   lk.lock();busy--;depth=max(depth,d);
   if(in)geo++;else if(r.ok){val++;lv[r.level]++;worst=max(worst,r.bound);}
   else{int j=r.split;double m=j==0?std::sqrt(b[0].l*b[0].h):b[j].l+(b[j].h-b[j].l)/2;
    if(!(m>b[j].l&&m<b[j].h)||d>120){fail=stop=true;printf("UNRESOLVED depth %d\n",d);for(auto&x:b)printf(" [%.17g,%.17g]",x.l,x.h);puts("");}
    else{Box c=b;b[j].h=m;c[j].l=m;todo.push_back({b,d+1});todo.push_back({c,d+1});spl++;}}
   auto now=std::chrono::steady_clock::now();
   if(spl>=maxb||std::chrono::duration<double>(now-t0).count()>secs){if(!stop){stop=fail=true;printf("BUDGET open %zu\n",todo.size());if(!r.ok&&!in){printf("last bound %.5f split %d box",r.bound,r.split);for(auto&x:b)printf(" %.6g %.6g",x.l,x.h);puts("");}}}
   if(now-last>std::chrono::seconds(20)){last=now;fprintf(stderr,"%.0fs geo %ld val %ld (%ld %ld %ld) split %ld open %zu depth %d | %.5f",std::chrono::duration<double>(now-t0).count(),geo,val,lv[0],lv[1],lv[2],spl,todo.size(),depth,r.bound);for(auto&x:b)fprintf(stderr," %.4g:%.4g",x.l,x.h);fputs("\n",stderr);}
   cv.notify_all();}};
 vector<std::thread> th;for(int z=0;z<thr;z++)th.emplace_back(run);for(auto&t:th)t.join();
 { long roots=0;for(int z=0;z<9;z++)if(part<0||z%parts==part)roots++;if(!fail&&geo+val!=spl+roots){puts("ACCOUNTING");fail=true;} }
 printf("%s k %d T %ld/100000 part %d/%d geometry %ld value %ld levels %ld %ld %ld splits %ld depth %d largest_bound %.6f\n",fail?"FAIL":"PASS",k,num,part,parts,geo,val,lv[0],lv[1],lv[2],spl,depth,worst);
 return fail;}
