// Apply (38) and repeat the necessary endpoint tests with a 4000-rank trial.
#include "outer.hpp"
using namespace cert;
void tail_region(){
 constexpr int m=4000;
 I K=witness(m).h;
 Caps R;long n=0;
 std::vector<Box> todo={{{.0605,.0777},{.6122,.6618}}};
 while(!todo.empty()){
    Box B=todo.back();todo.pop_back();++n;
    auto [r,Q]=B;
    auto split=[&](){auto [u,b]=divide(B,2.);todo.push_back(u);todo.push_back(b);};
    if(cut(r-.25*(Q-.64),{.06714,.07252}).empty())continue;
    Domain D(r,Q,K,0);
    if(!cap(D))continue;
    if(Q.width()>.0025){split();continue;}
    require(D.Q.subset({.50,.75})&&D.r.l>=.042&&D.J.l>=1.13&&D.beta.l>=1.03,"metric");
    I Bmax=I(0,min(.00256,tightened_B(D).h));
    if(Q.width()>.00002){
      Caps tmp;
      if(!restrict_large(D,m,Bmax,tmp))continue;
      split();continue;
    }
    restrict_large(D,m,Bmax,R);
 }
 R.print();
 require(R.n>0&&R.box.r.subset({.06743,.06836})&&R.box.Q.subset({.63871,.64144}),"endpoints");
 require(R.B.h<=.000128&&R.am.h<=.000538&&R.k.subset({4.0378,4.03878}),"shape");
 require(R.band.subset({.06775,.06801}),"band");
 printf("PASS m>=4000, endpoint nodes=%ld\n",n);
}

#include "criterion.hpp"
namespace mesh {
struct Haz:Test{
  double lo=1e8,hi=-1e8,ml=1e8,mh=-1e8;
  bool first,middle;
  bool single(I ep){
    // At the first rank U_0 is constant. All suffix bounds retain Env::xi.
    if(first)e.P=e.P1=0;
    I origin=first?e.r:middle?I(.1794,.1800):cut(e.Q-3*e.am,I(e.r.l,e.Q.h));
    if(!prepare(origin,3,ep))return true;
    if(B.l<=0)return false;
    auto g=calc<1>(terms1),d=calc<2>(terms2);
    I L(.125,.931),W(0,.931);
    for(int i=0;i<8;i++){
       I lc=g.eval(L,W),rc=d.eval(L,W);
       if(!narrow(L,-(A+eps*lc)/B)||!narrow(W,-(A+eps*rc)/B))return true;
       I ll=L.mid(),wr=W.mid();
       if(!narrow(L,ll-(zero(ll)+eps*lc)/B)||!narrow(W,wr-(zero(wr)+eps*rc)/B))return true;
       I dif=eps*(lc-rc)/B;
       if(!narrow(W,L+dif)||!narrow(L,W-dif))return true;
    }
    I eqleft=g.eval(L,W),eqright=d.eval(L,W);
    I del=cut(W-L,eps*(eqleft-eqright)/B);
    if(del.empty())return true;
    auto [D,tilde,add]=difference(L,del);
    I den=B+eps*add;
    if(den.l<=0)return false;
    I W1=(3-2*L)*A+D+tilde+den*2*sq(L)/(1+2*eps*L);
    I y0=L.mid();
    I W2=B*((4*y0-3)*y0+(4*(L+y0)-3)*(L-y0)) +D+tilde +
         eps*(-(3-2*L)*eqleft+(add-2*B*L)*2*sq(L)/(1+2*eps*L));
    I wt=cut(W1,W2);
    if(wt.empty())return true;
    I curvature=wt*(1+2*eps*L)/(den*sq(q)*(1+eps*L)*(1-eps*W));
    // The second difference of the masses, scaled by P_{i+2}/(P_m a^3).
    I dc=1+eps*(2*L+q);
    I base=(L+q)*(2*L+q);
    I X1=(3-2*L)*A+D+tilde+den*base/dc;
    I X2=B*(4*sq(y0)-3*(1-q)*y0+sq(q)+(4*(L+y0)-3*(1-q))*(L-y0)) +D+tilde +
         eps*(-(3-2*L)*eqleft+(add-B*(2*L+q))*base/dc);
    I xm=cut(X1,X2);
    if(xm.empty())return true;
    I mass=xm*dc/(den*sq(q)*(1+eps*L)*(1-eps*W));
    if(middle){mh=max(mh,mass.h);return mass.h<0;}
    ml=min(ml,mass.l);
    if(mass.l<=0)return false;
    if(first){lo=min(lo,curvature.l);return curvature.l>0;}
    hi=max(hi,curvature.h);return curvature.h<0;
  }
};
}

using namespace mesh;
int main(){
 tail_region();
 constexpr int nr=48,nq=64,ne=24;
 auto piece=[](I x,int i,int n){return cut(x,x.l+(I(x.h)-x.l)*I(i,i+1)/n);};
 Haz t;
 long cnt=0;
 for(int mode=0;mode<3;mode++){
   cnt=0;t.first=mode==0;t.middle=mode==2;
   for(int i=0;i<nr;i++)for(int j=0;j<nq;j++){
     I r=piece({.06743,.06836},i,nr),Q=piece({.63871,.64144},j,nq),band(.06775,.06801);
     if(!narrow(r,band+.25*(Q-.64))||!narrow(Q,.64+4*(r-band)))continue;
     t.e.init(r,Q,I(4.0378,4.03878),I(0,.000128),.000538);
     I xi=t.e.A/(4000*r);
     I cap=I(0,(xi*(1+xi)).h);
     if(t.middle)cap.h=min(cap.h,(t.e.am/.1794).h);
     else if(!t.first)cap.h=min(cap.h,(t.e.am/(Q-3*t.e.am)).h);
     for(int n=0;n<ne;n++){
       I ep=piece(cap,n,ne);
       if(!t.single(ep)){
         printf("FAIL %d ",mode);for(I x:{r,Q,ep,t.A,t.B})show(x);printf("lo %.8g hi %.8g mass %.8g %.8g\n",t.lo,t.hi,t.ml,t.mh);return 1;
       }
       cnt++;
     }
   }
   require(cnt>0,"nonempty endpoint grid");
   if(t.middle)printf("PASS middle mass, upper margin %.8g checks=%ld\n",t.mh,cnt);
   else if(t.first)printf("PASS first triple, lower margin %.8g checks=%ld\n",t.lo,cnt);
   else printf("PASS last triple, upper margin %.8g checks=%ld\n",t.hi,cnt);
   if(!t.middle)printf("PASS endpoint mass, running lower margin %.8g\n",t.ml);
   fflush(stdout);
 }
}
