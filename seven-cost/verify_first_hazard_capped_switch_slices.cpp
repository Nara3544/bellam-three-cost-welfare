#include <cassert>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <array>
#include <cstdlib>
#ifdef NDEBUG
#error Do not disable assertions
#endif
#if __cplusplus < 202002L
#error C++20 required (signed shifts must round downward)
#endif
using namespace std;
using I=int64_t; using W=__int128;
// Closed interval endpoints are integer multiples of 2^-36.
// Each product uses 128 bits and narrows only after a bounds check.
const I B=I(1)<<36;
const int D=12;
constexpr I LIMIT=I(1)<<58;
struct Error{};
I narrow(W x){if(x< -LIMIT||x>LIMIT)throw Error{};return I(x);}
struct A{
 I l,h;
 A(I x=0):l(narrow(W(x)*B)),h(l){}
 A(W x,W y):l(narrow(x)),h(narrow(y)){assert(x<=y);}
};
A operator+(A a,A b){return A(a.l+b.l,a.h+b.h);}
A operator-(A a,A b){return A(a.l-b.h,a.h-b.l);}
A operator-(A a){return A(-a.h,-a.l);}
A operator*(A a,A b){
 if(a.l>=0&&b.l>=0)return A((W(a.l)*b.l)>>36, (W(a.h)*b.h+(B-1))>>36);
 W e=W(a.l)*b.l,f=W(a.l)*b.h,g=W(a.h)*b.l,h=W(a.h)*b.h;
 return A(min(min(e,f),min(g,h))>>36,(max(max(e,f),max(g,h))+(B-1))>>36);
}
A inv(A a){if(a.l<=0)throw Error{};return A((W(B)*B)/a.h,(W(B)*B+a.l-1)/a.l);}
A operator/(A a,A b){return a*inv(b);}



using Box=array<A,7>;
constexpr int dim=7;
I abs1(I x){return x<0?-x:x;}
I floor1(W x){return narrow(x>>36);}
I ceil1(W x){return narrow((x+B-1)>>36);}
struct T{
 I c,e,d[dim];
 T(I n=0):c(narrow(W(n)*B)),e(0),d{}{}
 T(A x):c((x.l+x.h)>>1),e(x.h-c),d{}{}
 T(A x,int k):T(x){d[k]=e;e=0;}
 I range()const{
   W r=e;
   for(int i=0;i<dim;++i)r+=abs1(d[i]);
   return narrow(r);
 }
 A value()const{I r=range();return A(c-r,c+r);}
};
T operator+(const T&a,const T&b){
 T t;t.c=narrow(a.c+b.c);t.e=narrow(a.e+b.e);
 for(int i=0;i<dim;++i)t.d[i]=narrow(a.d[i]+b.d[i]);
 return t;
}
T operator-(const T&a,const T&b){
 T t;t.c=narrow(a.c-b.c);t.e=narrow(a.e+b.e);
 for(int i=0;i<dim;++i)t.d[i]=narrow(a.d[i]-b.d[i]);
 return t;
}
T operator*(const T&a,const T&b){
 T t;t.c=floor1(W(a.c)*b.c);
 for(int i=0;i<dim;++i)t.d[i]=floor1(W(a.c)*b.d[i]+W(b.c)*a.d[i]);
 t.e=narrow(ceil1(W(abs1(a.c))*b.e+W(abs1(b.c))*a.e+W(a.range())*b.range())+8);
 return t;
}

T inv(const T&a){
 I k=a.range(),l=a.c-k;
 if(l<=0)throw Error{};
 T t;t.c=narrow(W(B)*B/a.c);
 A coeff=A(t.c,t.c+1)*A(t.c,t.c+1);
 for(int i=0;i<dim;++i)t.d[i]=floor1(-W(coeff.l)*a.d[i]);
 I residual=narrow(ceil1(W(a.e)*coeff.h+W(k)*(coeff.h-coeff.l))+8);
 I quadratic=ceil1(W(ceil1(W(k)*coeff.h))*narrow((W(B)*k+l-1)/l));
 t.c=narrow(t.c+quadratic/2);t.e=narrow(residual+(quadratic+1)/2);
 return t;
}
T operator/(const T&a,const T&b){return a*inv(b);}
const T K(A(B*462573/100000,(B*462573+99999)/100000));
const A bound(172*B/462573,(172*B+462572)/462573);
const A one(1);
const array<int,7> lm={10,12,14,16,18,18,19},hm={22,26,30,32,34,36,28};
struct Eval{
 T g[6],mu[6],b[6],ell[7],z[6],dq[7],part[7],ta[7],D[6],Z[6],W[6],bot[7],top[7],V,Y,H,R;
 Eval(const Box&box,const T* ss=nullptr){T a[7];for(int i=0;i<7;++i)a[i]=T(box[i],i);
   T s=ss?*ss:a[6];Y=1-s;ta[6]=0;part[0]=0;dq[6]=1;
   for(int i=5;i>=0;--i){ta[i]=ta[i+1]+a[i];b[i]=1+ta[i+1];dq[i]=dq[i+1]*(1-a[i]);}
   V=1+ta[0]*Y;
   T d=0,pp=1;
   for(int i=0;i<6;++i){
    pp=pp*(1-a[i]);
    d=d+a[i]*(inv(pp)-Y);
    W[i]=a[i]*Y;
    D[i]=s+part[i]*Y;part[i+1]=part[i]+a[i];
    Z[i]=s+part[i+1]*Y;
    z[i]=Z[i]/V;
   }
   ell[0]=d/K;
   R=inv(K)-ta[0];
   for(int i=0;i<6;++i){
    ell[i+1]=(1-a[i])*ell[i]+a[i]*Z[i];
    R=R+ell[i]*(a[i]/Z[i]+W[i]*W[i]/(D[i]*Z[i]*V));
   }
   R=R+ell[6]/V;
   bot[6]=0;
   for(int i=5;i>=0;--i)bot[i]=(1-a[i])*bot[i+1]+W[i]*(inv(D[i])+ta[i+1]/Z[i]);
   top[0]=0;
   H=0;
   for(int i=0;i<6;++i){
    top[i+1]=(1-a[i])*top[i]+ell[i]*a[i]*W[i]*(D[i]+Z[i])/Z[i]/D[i]/D[i];
    g[i]=a[i]*(top[i]+(1+bot[0])/(K*dq[i])+1+bot[i+1]-
          ell[i]*(ta[i+1]*Y/Z[i]/Z[i]+(1+part[i+1]*Y)/D[i]/D[i]));
    H=H+b[i]*g[i];
   }
   for(int j=1;j<6;++j){
    T late=0,early=0;
    for(int i=1;i<j;i++)early=early+(part[i+1]-a[0])*g[i];
    for(int i=j;i<6;i++)late=late+b[i]*g[i];
    mu[j]=(late*(1+part[j]-a[0])+early*ta[j])/b[0];
   }
 }
};

struct Cuts{
 long long calls=0,inners=0,mus=0,activity=0,spread=0,shift=0,quadratic=0,tri=0;
 int depth=0;
} ct;
A exact(I x){return A(x,x);}
A sq(A x){
 if(x.l>=0)return x*x;
 if(x.h<=0)return (-x)*(-x);
 I z=max(-x.l,x.h);return A(0,(W(z)*z+B-1)>>36);
}
A posRange(I hi){return A(0,max(I(0),hi));}
const A k=K.value();
bool masses(const Box& x){
 I ALo=0,AHi=0;
 for(int i=0;i<6;i++){ALo+=x[i].l;AHi+=x[i].h;}
 return AHi<=3*B/8||ALo>=3*B/4;
}
bool diagOutside(const Box& x){
 for(int j=0;j<7;j++)if(x[j].h<=lm[j]*B/256||x[j].l>=hm[j]*B/256)return true;
 return false;
}
bool onContact(const Box& x){
 for(int j=0;j<7;j++)if(x[j].l<lm[j]*B/256||x[j].h>hm[j]*B/256)return false;
 return true;
}
bool checkKKT(const Eval& e) {
 for(int i=1;i<6;i++)if(e.mu[i].value().l<0)return false;
 return true;
}
bool prize(const Box& x,const Eval&e,bool expensive) {
 bool signs=checkKKT(e);
 // Use weak diagonal certificate on precisely the exterior, including its
 // boundary by continuity (at strictly positive switch and hazards).
 if(signs&&(diagOutside(x)||e.R.value().l>=0)){++ct.mus;return true;}

 const A z1=e.z[0].value(),q=e.dq[0].value();
 // Existing bound r0 may already be positive for intervals up to
 // a diagonal switch boundary by monotonicity in s*.

 if(z1.l<=0||q.l<=0)throw Error{};
 const A xd=x[6],v=e.V.value(),aa=x[0];
 if((k*xd+v-inv(q)).h<0){++ct.activity;return true;}
 const A sa=(z1/q-aa)/(k*z1+1-aa),sl=exact(max(B/37,sa.l));
 if(sl.l>xd.h){++ct.activity;return true;}
 A bsum(1);for(int j=1;j<6;j++)bsum=bsum+x[j];
 const A hg=bsum*(xd-sl)/(v*(sl+aa*(1-sl)));
 if(hg.h<0){++ct.activity;return true;}
 const A hgpos=posRange(hg.h),r0=e.R.value();
 A dm[6],bb[6],tt[6],pp[6],qloss(0),lploss(0);
 bool qready=true;
 A bt(0),pre(0);
 for(int i=5;i>=0;i--){bb[i]=1+bt;bt=bt+x[i];tt[i]=bt;}
 pp[0]=0;for(int i=1;i<6;i++){pre=pre+x[i];pp[i]=pre;}
 for(int j=1;j<6;j++)dm[j]=exact(max(I(0),-e.mu[j].value().l))*(1+x[j]);
 for(int i=1;i<6;i++){
  A vv(0);
  for(int j=1;j<6;j++)if(dm[j].h>0){
   A c=i>j ? pp[j]/bb[0] : bb[j]*(1/tt[i]-1/bb[0]);
   vv=vv+dm[j]*c;
  }
  lploss=posRange(max(lploss.h,vv.h));
 }
 if((r0-lploss*hgpos).l>=0){++ct.spread;return true;}
 for(int j=1;j<6;j++)if(dm[j].h>0){
  A bp=1,bq=1,top(0);
  for(int i=j+1;i<6;i++)bp=bp*(1-x[i]);
  for(int i=0;i<j;i++)bq=bq*(1-x[i]);
  const A beta=x[j]*((13*bp-1)/12+(13-inv(q))*bq/(12*k));
  for(int i=1;i<6;i++){
   A c=i>j ? pp[j]/bb[0] : bb[j]*(1/tt[i]-1/bb[0]);
   top=posRange(max(top.h,c.h));
  }
  A zj=e.z[j].value();
  A loss=dm[j]*posRange(min((1-zj).h,(hgpos*top).h));
  if(beta.l>0){
    const A vc=zj*sq(dm[j])/(2*beta);
    loss=posRange(min(loss.h,vc.h));
  }
  qloss=qloss+loss;
 }
 if((r0-qloss).l>=0){++ct.quadratic;return true;}
 if(!expensive)return false;
 // Shifted diagonal reference; η is a mathematically enclosed logarithm, 
 // and all five order coefficients must be nonnegative.

 int trial[19]={26,32,34,28,30,24,22,36,20,38,40,44,48,56,64,18,16,21,27};
 if(e.H.value().h<0){
  // Try an ordered earlier/log-stationary reference first; the fixed order
  // affects only runtime and must not exclude any initial geometry.
  int base=int((x[6].l+x[6].h)/(2*(B/256))),candidate=min(68,base+7);
  for(int i=0;i<19;i++)if(trial[i]==candidate)swap(trial[i],trial[0]);
 }
 for(int c:trial){
  try{
   Box r=x;r[6]=exact(c*(B/256));
   Eval u(r);if(!checkKKT(u))continue;
   const A nz=u.z[0].value();if(nz.l<=0)continue;

   // Work in affine coordinates for shared hazards in the shift penalty.
   T rat=e.z[0]/u.z[0],om=1-1/rat;
   A eta(om.value().l,(rat-1).value().h);
   if((u.R+(u.H/u.b[0])*u.z[0]*T(eta)).value().l>=0){++ct.shift;return true;}
  }catch(const Error&){}
 }
 return false;
}


// Certify R and all μ on a whole matched box by using a single
// affine enclosure of the refined signed penalty.
bool affineLinearSpread(const Box& x,const Eval& e){
 T a[7];for(int i=0;i<7;i++)a[i]=T(x[i],i);
 T lo=(e.z[0]/e.dq[0]-a[0])/(K*e.z[0]+1-a[0]);
 T low=T(A(B/37,B/37));
 const A d=(lo-low).value();
 if(d.l>=0)low=lo;
 else if(d.h>0)return false; // main estimator already handles crossing
 T hor=(e.b[0]*(a[6]-low))/(e.V*(low+a[0]*(1-low)));
 if(hor.value().h<0){++ct.activity;return true;}
 if(hor.value().l<0)return false;
 T loss[6];
 for(int i=1;i<6;i++){
  A al=e.mu[i].value();
  if(al.l>=0)loss[i]=0;
  else if(al.h<=0)loss[i]=(0-e.mu[i])*(1+a[i]);
  else loss[i]=T(A(0,-al.l))*(1+a[i]);
 }
 for(int k=1;k<6;k++){
  T slope=0;
  for(int i=1;i<6;i++){
   T w=k>i?(e.part[i+1]-a[0])/e.b[0]:
         e.b[i]*(inv(e.ta[k])-inv(e.b[0]));
   slope=slope+loss[i]*w;
  }
  if((e.R-slope*hor).value().l<0)return false;
 }
 ++ct.spread;return true;
}
bool lowerDepth(const Box& x,const Eval&e){
 // Sharply compare the diagonal deficit to endpoint whenever dR/ds
 // has signed H; retain true matched multipliers from the original box.
 const A hh=e.H.value();
 if(hh.l<0&&hh.h>0)return false;
 Box xx=x;xx[6]=exact(hh.l>=0?x[6].l:x[6].h);
 Eval f(xx);
 const A ff=f.R.value(),rr=e.R.value();
 if(ff.l<=rr.l)return false;
 Eval q=e;
 q.R=T(A(ff.l,max(ff.l,rr.h)));
 return prize(x,q,false);
}

bool shiftedTube(const Box& x,const Eval&e) {
 // Controlled shifted radial inequality with all tangent slopes positive,
 // and interval demand on s* only from its matched-first z1.
 const A hh=e.H.value();
 if(hh.h>0&&hh.l<0)return false;
 const A aa=x[0],q=e.dq[0].value(),Z=e.z[0].value(),K=k;
 if(Z.l<=0||q.l<=0)return false;
 const A sa=(Z/q-aa)/(K*Z+1-aa);
 if(sa.l>x[6].h)return true; // activity of raw profile impossible
 // Hazard-dependent affine shift. Fraction of spacing is chosen from
 // finitely many exact rational constants; never change initial target box.
 for(int j:{4,8,12,16,-4,-8,-12,-16}){
  try{
   if((j>0&&hh.h>0)||(j<0&&hh.l<0))continue;
   Box test=x;
   I t=j*(B/256);
   test[6]=A(x[6].l+t,x[6].h+t);
   if(test[6].l<=0||test[6].h>=B)continue;
   Eval o(test);
   if(!checkKKT(o))continue;
   T rat=e.z[0]/o.z[0]-1;
   A bx=rat.value();
   if(bx.l<=-B)continue;
   const A r=exact(min(B,B+bx.l));
   const T et=rat-T(posRange((sq(bx)/(2*sq(r))).h));
   if((o.R+(o.H/o.b[0])*o.z[0]*et).value().l>=0){++ct.shift;return true;}
  }catch(const Error&){}
 }
 return false;
}

bool lowerSwitchLong(const Box& x){
 // A very coarse active test from the fact that for a strict violation
 // s* is itself active. Tight q bounds at the unique min A endpoints
 // improve this when dominated by early switch box slices.
 A q(1),loA(0);for(int j=0;j<6;j++){
  const A aj=exact(x[j].l);
  q=q*(1-aj);loA=loA+aj;
 }
 // d*=1/q-1−(1−s*)A increases in all a, d*−Ks* decreases in s* for A<K.
 const A h=exact(x[6].h);
 if((inv(q)-1-loA*(1-h)-k*h).l>0){++ct.activity;return true;}
 return false;
}

bool scaledShift(const Box& x,const Eval&e){
 const A ww=e.H.value();
 if(ww.l<=0&&ww.h>=0)return false;
 T center(x[6],6);
 for(int k:{9,10,11,12,13,7,6,5}){
  try {
   const T s=center*k/8;
   if(s.value().l<=0||s.value().h>=B)continue;
   if(ww.h<0&&k<8)continue;
   if(ww.l>0&&k>8)continue;
   Eval o(x,&s);
   if(!checkKKT(o))continue;
   T rat=e.z[0]/o.z[0]-1;
   A bx=rat.value();if(bx.l<=-B)continue;
   const A ref=exact(min(B,B+bx.l));
   if((o.R+(o.H/o.b[0])*o.z[0]*(rat-T(posRange((sq(bx)/(2*sq(ref))).h)))).value().l>=0){++ct.shift;return true;}
  }catch(const Error&){}
 }
 return false;
}

bool affineHessPenalty(const Box& x,const Eval&e) {
 // Rich composition of exactly known spread budget and per-row
 // log-convex curvature: optimal loss solves a boxwise separable
 // constrained quadratic. Use any nonnegative multiplier λ to
 // get an explicitly checkable dual bound when lower μ is negative.
 T a[7];for(int i=0;i<7;i++)a[i]=T(x[i],i);
 const A az=e.z[0].value(),Q=e.dq[0].value();
 if(az.l<=0||Q.l<=0)return false;
 const A sw=(az/Q-x[0])/(k*az+1-x[0]);
 const A slo=exact(max(B/37,sw.l)),sx=x[6];
 const A hg=e.b[0].value()*(sx-slo)/(e.V.value()*(slo+x[0]*(1-slo)));
 if(hg.h<0){++ct.activity;return true;}
 const A hq=posRange(hg.h);
 A minus[6],bb[6],shape[6],den[6],coeff[6];
 for(int j=1;j<6;j++){
  const A z=e.z[j].value(),ae=x[j];
  if(z.l<=0)return false;
  minus[j]=exact(max(I(0),-e.mu[j].value().l))*(1+ae);
  A pref=1;for(int i=0;i<j;i++)pref=pref*(1-x[i]);
  A beta=ae*((13*e.dq[j+1].value()-1)/12+(13-inv(Q))*pref/(12*k));
  if(beta.l<=0)return false;
  bb[j]=beta;
  A sm(0);
  for(int i=1;i<6;i++){
   A w=i>j ? (e.part[j+1]-a[0]).value()/e.b[0].value() :
           e.b[j].value()*(1/e.ta[i].value()-1/e.b[0].value());
   sm=posRange(max(sm.h,w.h));
  }
  shape[j]=sm;
  den[j]=sq(minus[j])*z/(2*bb[j]);
 }

 // Let u_j=y_j (nonnegative); u_j≤Δz_j and 
 // Σ B_i Δ_i≤J imply any nonnegative λ and baseline γ_j≥0
 // chosen so Σ γ_j C_ji/B_i≤λ gives Σ γ_j u_j≤λJ.
 // Complete the independent square after substituting
 // c_j u_j≤γ_j u_j+(c_j−γ_j)_+u_j.
 A co[6][6],rho(0);
 for(int i=1;i<6;i++){
  A w(0);
  for(int j=1;j<6;j++){
   const A bj=e.b[j].value(),b1=e.b[0].value();
   co[j][i]=i>j?(e.part[j+1]-a[0]).value()/b1:
       bj*(inv(e.ta[i].value())-inv(b1));
   w=w+minus[j]*co[j][i];
  }
  rho=posRange(max(rho.h,w.h));
 }
 A quad=0;for(int j=1;j<6;j++)quad=quad+den[j];
 // γ_j = θ c_j (common θ) yields convex combination of
 // original LP cost and rowwise quadratic, minimized analytically.
 const A lpc=rho*hq;
 if(quad.h<=0)return false;
 A theta=1-lpc/(2*quad);
 I w=clamp((theta.l+theta.h)/2,I(0),I(B));
 A h=exact(w),res=h*lpc+sq(1-h)*quad;
 if((e.R.value()-res).l>=0){++ct.quadratic;return true;}
 return false;
}

bool supportAtOne(const Box& x,const Eval& e){
 const A a0=x[0];
 if(a0.h>a0.l+B/128)return false;
 const I m=(x[6].l+x[6].h)/2;
 // Several exact estimated switch centers, sensitive to a1,
 // while treating genuinely singular neighborhoods by subdivision.
 for(int d:{1,2,3,-1,-2,-3,4,5,-4,-5}){
  try {
    Box z=x;
    I ss=m+d*B/128; if(ss<=0||ss>=B)return false;
    z[6]=exact(ss); Eval r(z);
    if(!checkKKT(r))continue;
    T om=e.z[0]/r.z[0]-1;A M=om.value();
    if(M.l<=-B)continue;
    const A u=exact(min(B,B+M.l));
    if((r.R+(r.H/r.b[0])*r.z[0]*(om-T(posRange((sq(M)/(2*sq(u))).h)))).value().l>=0){++ct.shift;return true;}
  }catch(const Error&){}
 }
 return false;
}

bool fastKKTTrial(const Box& x,const Eval&e){
 // Use only certified affine trial arithmetic. A fast approximate
 // stationary reference is a heuristic selector, not a stationarity proof.
 Box cx=x;
 for(int i=0;i<6;i++)cx[i]=exact((x[i].l+x[i].h)/2);
 I l=B/40,h=9*B/32;
 try{
  for(int j=0;j<8;j++){
   I m=(l+h)/2;cx[6]=exact(m);Eval g(cx);
   if(g.H.c>0)h=m;else l=m;
  }
  const I m=(l+h)/2;
  for(int o:{0,1,2,3,4,-1,-2,-3}){
   I k=m+o*B/128;
   if(k<=0||k>=B)continue;
   Box u=x;u[6]=exact(k);Eval g(u);
   if(!checkKKT(g))continue;
   T t=e.z[0]/g.z[0]-1;A a=t.value();
   if(a.l<=-B)continue;
   const A cap=sq(a)/(2*sq(exact(min(B,B+a.l))));
   if((g.R+(g.H/g.b[0])*g.z[0]*(t-T(posRange(cap.h)))).value().l>=0){++ct.shift;return true;}
  }
 }catch(const Error&){}
 return false;
}
bool necessaryCap(const Eval&e) {
 const T cap=(K+1)*e.dq[0]*(e.V-1);
 if(cap.value().h<=B){++ct.activity;return true;}
 return false;
}
constexpr I B40=I(1)<<40;
constexpr I mid40=(B40/125+B40/4)/2;
constexpr I prefixLower = mid40/16, prefixUpper = (mid40+15)/16;
bool certifiedSixPrefix(const Box& x){
 // Compare the exact original 40-bit midpoint with 36-bit
 // endpoints; never round the shared cut inward.
 const auto L=[&](int i){return 16*x[i].h<=mid40;};
 const auto H=[&](int i){return 16*x[i].l>=mid40;};
 // d0000 = d00000 + d00001; d00011; and d011. The admissible
 // physical points already exceed 1/125, even if a 36-bit root has
 // a slightly lower outward endpoint than the 40-bit root.
 return L(1)&&((L(2)&&L(3)&&(L(4)||(H(4)&&H(5))))||
               (H(2)&&H(3)));
}
bool run(Box x,int d=0){
 ++ct.calls;ct.depth=max(ct.depth,d);
 if(masses(x)||certifiedSixPrefix(x)){++ct.tri;return true;}
 // There is no inward rounding: the intervening [floor,ceil]
 // stays a normal checked child, including the non-dyadic 40-bit cut.
 for(int j=1;j<6;j++)for(I edge:{prefixLower,prefixUpper})
  if(x[j].l<edge && edge<x[j].h){
   Box y=x; x[j].h=edge; y[j].l=edge;
   return run(x,d+1)&&run(y,d+1);
  }
 if(onContact(x)){++ct.inners;return true;}
 if(!diagOutside(x)){
  for(int i=0;i<7;i++){
   I lo=lm[i]*B/256,hi=hm[i]*B/256;
   if(x[i].l<lo&&x[i].h>lo){Box y=x;x[i].h=lo;y[i].l=lo;return run(x,d+1)&&run(y,d+1);}
   if(x[i].l<hi&&x[i].h>hi){Box y=x;x[i].l=hi;y[i].h=hi;return run(x,d+1)&&run(y,d+1);}
  }
 }
 try{
   if(lowerSwitchLong(x))return true;
   const A as=A(x[0].l+x[1].l+x[2].l+x[3].l+x[4].l+x[5].l,
                  x[0].h+x[1].h+x[2].h+x[3].h+x[4].h+x[5].h);
   // Conditional physical q upper bound and matched-active cheap exclusion.
   // No expensive affine reciprocal at physically impossible boxes.
   const A T=1-as/6,T3=T*T*T;
   if((T3*T3*(1+as*(1-x[6])+k*x[6])).h<B){++ct.activity;return true;}
   Eval e(x);

   if(necessaryCap(e))return true;
   if(prize(x,e,d>=9&&d%4==0))return true;
   if(d%5==0&&lowerDepth(x,e))return true;
   if(d%5==0&&affineLinearSpread(x,e))return true;
   if(d%7==0&&affineHessPenalty(x,e))return true;
   if(d%8==0&&shiftedTube(x,e))return true;
   if(d%10==0&&scaledShift(x,e))return true;
   if(d%5==0&&supportAtOne(x,e))return true;
   if(d%7==0&&fastKKTTrial(x,e))return true;
   if(d>=120||ct.calls>=250000000){
     fprintf(stderr,"Undecided depth=%d calls=%lld R=%f:%f H=%f:%f\n",d,ct.calls,double(e.R.value().l)/B,double(e.R.value().h)/B,double(e.H.value().l)/B,double(e.H.value().h)/B);
     for(A p:x)fprintf(stderr,"[%f,%f] ",double(p.l)/B,double(p.h)/B);fputc('\n',stderr);
     for(int i=1;i<6;i++)fprintf(stderr,"mu%d [%f,%f] ",i,double(e.mu[i].value().l)/B,double(e.mu[i].value().h)/B);fputc('\n',stderr);
     return false;
   }
 }catch(const Error&){if(d>=120||ct.calls>=250000000){fprintf(stderr,"range-error box at %d\n",d);for(A p:x)fprintf(stderr,"[%f,%f] ",double(p.l)/B,double(p.h)/B);fputc('\n',stderr);return false;}}
 if(ct.calls%100000==0)fprintf(stderr,"calls=%lld depth=%d mu=%lld act=%lld LP=%lld sq=%lld shift=%lld inner=%lld mass=%lld\n",ct.calls,ct.depth,ct.mus,ct.activity,ct.spread,ct.quadratic,ct.shift,ct.inners,ct.tri);


 int j=-1;I wi=0;
 array<I,7> rel{};
 try{
  Eval e(x);
  const A mm=e.R.value();
  for(int i=0;i<7;i++){
   I wr=abs1(e.R.d[i]);
   I mg=0;for(int m=1;m<6;m++)if(e.mu[m].value().l<0)mg=max(mg,abs1(e.mu[m].d[i]));
   rel[i]=max(wr,mg/16);
  }
 }catch(const Error&){}
 I mWidth=0;
 for(int i=0;i<7;i++)mWidth=max(mWidth,x[i].h-x[i].l);
 for(int i=0;i<7;i++){
   I v=x[i].h-x[i].l;
   I w=max(v/64,rel[i]);
   if(v>=2 && v>=mWidth/2 && w>wi){j=i;wi=w;}
 }
 if(j<0||x[j].h-x[j].l<2)return false;
 Box y=x;I m=(x[j].l+x[j].h)/2;x[j].h=m;y[j].l=m;
 return run(x,d+1)&&run(y,d+1);
}
int main(int argc,char**argv){
 Box x;
 for(int j=0;j<6;j++)x[j]=A(B/125,B/4);
 x[6]=A(B/37,9*B/32);
 int c=-1;
 if(argc>1){
  c=atoi(argv[1]);if(c<0||c>14)return 2;
  for(int i=0;i<7;i++){
   I lo=lm[i]*B/256,hi=hm[i]*B/256;
   if(c==i*2){x[i].h=lo;break;}
   if(c==i*2+1){x[i].l=hi;break;}
   x[i]=A(lo,hi);
  }
 }


 int kind=-1;
 if(argc>2){
  kind=atoi(argv[2]);if(kind<0||kind>2)return 2;
  if(kind==0)x[0].h=B/32;
  if(kind==1)x[0]=A(B/32,10*B/256);
  if(kind==2)x[0]=A(B/69,B/48);
 }

 
 if(argc>3){
  const I band=atoi(argv[3]);
  if(c!=0||kind!=0||band<0||band>=8)return 2;
  const I l=B/125,h=B/32,w=h-l;
  x[0]=A(l+w*band/8,l+w*(band+1)/8);
 }
 // Strict canonical violations additionally satisfy the independently
 // verified TWO-EXTREME-MASS caps. Do not interpret a capped PASS as
 // nonnegativity of the unrelaxed forced deficit on the omitted wedge.
 if(c!=0 || (kind!=0&&kind!=1) || argc>5)return 2;
 const I high = x[0].h<=B/36 ? 15*B/64 :
                x[0].h<=B/32 ? 121*B/512 : 123*B/512;
 for(int j=1;j<6;j++)x[j].h=high;
 int slab=-1;
 if(argc==5){
  if(kind!=0)return 2;
  slab=atoi(argv[4]);
  if(slab<0||slab>5)return 2;
  // Predefined switch cuts shared by all six closed proof slices.
  const array<I,7> cts{B/37,14*B/256,18*B/256,22*B/256,27*B/256,39*B/256,9*B/32};
  x[6]=A(cts[slab],cts[slab+1]);
  fprintf(stderr,"OCTANT %d SWITCH-SLAB %d bounds",atoi(argv[3]),slab);
  for(A a:x)fprintf(stderr," [%lld,%lld]",(long long)a.l,(long long)a.h);
  fputc('\n',stderr);
 }
 bool ok=run(x);
 printf("CAPPED OUTER %s cell=%d part=%d calls=%lld depth=%d mu=%lld act=%lld LP=%lld sq=%lld shift=%lld inner=%lld mass=%lld\n",
        ok?"PASS":"FAIL",c,kind,ct.calls,ct.depth,ct.mus,ct.activity,ct.spread,ct.quadratic,ct.shift,ct.inners,ct.tri);
 return !ok;
}
