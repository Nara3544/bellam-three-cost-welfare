// A two-dimensional test for near-minimizers. No stationary equations in Stage 1.
#include "end.hpp"
namespace {
long boxes=0,kept=0;
I boxR,boxA,boxK;
I threshold(){return I(203)/50;}
void keep(I r,I A,I K=0){
 auto add=[&](I&z,I v){z=kept?hull(z,v):v;};
 add(boxR,r);add(boxA,A);add(boxK,K);++kept;
}
bool feasible(I r,I A){
 I C=(1+I(r.l))*expI(A.l);
 I d=(1+I(r.l))*(expI(A.l)-1)-A.l;
 I L=logI(1+I(A.l)/r.h);
 I B=A.h;
 I J=sq(B)/4;
 if(r.l>0)J=J-r.l*B/2+sq(I(r.l))*logI(1+B/r.l)/2;
 I Q=r+A,base=C+d*L-threshold()*B;
 return base.l<=0||(base+(d/Q.h-threshold())*J.h).l<=0;
}
void explore(I r,I A,int level,bool stationary){
 need(++boxes<1000000&&level<100,"continuum split");
 if(!feasible(r,A))return;
 if(!stationary){
  if(r.l>.005&&(r+A).h<.98){keep(r,A);return;}
 }else if((r+A).h<1.3&&r.wid()<.012&&A.wid()<.026){
  I Q=r+A,H=hc(r,Q),C=(1+r)*expI(A),d=C-1-Q;
  I G=(r-1)*H+(1+Q)*logI(1+A/r)-A;
  if(!G.low(A.l))return;
  I K=(1+Q+d*(1+H))/G;
  if(!K.high(threshold().h))return;
  endbox::Point p{r,A,K};
  for(int i=0;i<6;i++){
   auto f=endbox::residual(p);
   for(auto v:f)if(!v.has(0))return;
   if(!endbox::contract(p))return;
  }
  r=p[0];A=p[1];
  if(r.wid()+A.wid()<1.e-7){keep(r,A,p[2]);return;}
 }
 if(2*r.wid()>A.wid()){
  double v=r.mid();explore(I(r.l,v),A,level+1,stationary);explore(I(v,r.h),A,level+1,stationary);
 }else{
  double v=A.mid();explore(r,I(A.l,v),level+1,stationary);explore(r,I(v,A.h),level+1,stationary);
 }
}
I jacobian(const endbox::Point&p){
 using namespace endbox;
 std::array<J,M> h{};
 for(int i=0;i<M;i++){h[i]=p[i];h[i].g[i]=1;}
 auto v=residual(h);
 auto a=v[0].g,b=v[1].g,c=v[2].g;
 return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
// Coefficients are derivatives divided by factorial. ODEs for h, T and U.
using Jet4=std::array<I,5>;
Jet4 density(I q,I r,I A,I K){
 I Q=r+A,C=(1+r)*expI(A),d=C-1-Q,h0=1+hc(r,Q);
 I G=(r-1)*(h0-1)+(1+Q)*logI(1+A/r)-A;
 I H=hc(q,Q),T=-2*(1+q)*H+2*(Q-q)-1+expI(2*(q-Q))
         +2*(1+Q)*expI(2*q)*(logI(Q/q)+eis(2*Q)-eis(2*q));
 I U=K*(q-1)+(d+K*(1-r))*expI(r-q);
 Jet4 invq{inv(q)},h{1+H},v{T},u{U},sqinv{},psi{},zw{},sqrtd{};
 for(int i=0;i<=4;i++){
  I sh=q*h[i]+(i?h[i-1]:I(0));
  I E=(i?I(0):Q)-sh;
  if(i<4){
   invq[i+1]=-invq[i]/q;
   h[i+1]=(h[i]-(1+Q)*invq[i])/(i+1);
   v[i+1]=2*(v[i]-E)/(i+1);
   u[i+1]=(K*(i==0?q:I(i==1))-u[i])/(i+1);
  }
  // psi=(1-Q+(1+Q)q-q^2 h)/2 + T
  I q2h=q*sh+(i?q*h[i-1]:I(0))+(i>1?h[i-2]:I(0));
  psi[i]=((i?I(0):1-Q)+(1+Q)*(i?I(i==1):q)-q2h)*.5+v[i];
  for(int j=0;j<=i;j++)sqinv[i]=sqinv[i]+invq[j]*invq[i-j];
  I z=h[i]+sh-(i?I(0):1+Q);
  I value=((i?I(0):C*h0)+K*z)*.5;
  for(int j=0;j<=i;j++)for(int k=0;k<=i-j;k++)value=value+psi[j]*u[k]*sqinv[i-j-k];
  zw[i]=value/G;
  if(!i){
   need(zw[0].l>0,"positive density");
   sqrtd[0]=root(zw[0]);
  }else{
   I t=zw[i];
   for(int j=1;j<i;j++)t=t-sqrtd[j]*sqrtd[i-j];
   sqrtd[i]=t/(2*sqrtd[0]);
  }
 }
 return sqrtd;
}
void coefficient(const endbox::Point&p){
 I r=p[0],A=p[1],K=p[2],J=0,all;
 constexpr int n=2048;
 I step=A/n;
 for(int i=0;i<n;i++){
  I q=r+A*I(2*i+1)/(2*n);
  auto f=density(q,r,A,K),g=density(r+A*I(i,i+1)/n,r,A,K);
  J=J+step*(f[0]+sq(step)*f[2]/12+powi(step,4)*g[4]/80);
  all=i?hull(all,g[0]):g[0];
 }
 I odds=sq(J),rate=odds/sq(1+K);
 printf("PASS expansion mesh=%d ",n);
 all.print("sqrtA=");J.print("integral=");odds.print("K1=");rate.print("gamma1=");puts("");
}
} // namespace
int main(){
 envcheck();
 explore(I(0,32),I(.19,4),0,false);need(kept,"no near-minimum");
 printf("PASS sublevel K<=203/50 Q<.98 r>.005 nodes=%ld kept=%ld ",boxes,kept);
 boxR.print("r=");boxA.print("A=");puts("");fflush(stdout);
 boxes=kept=0;
 explore(I(.0049,1),I(.19,1),0,true);need(kept,"no stationary point");
 endbox::Point p{boxR,boxA,boxK};
 for(int j=0;j<10;j++)need(endbox::contract(p),"continuum interval Newton");
 I det=jacobian(p);need(!det.has(0),"singular fixed point");
 printf("PASS continuum stationary nodes=%ld kept=%ld ",boxes,kept);
 p[0].print("r=");p[1].print("A=");p[2].print("K=");(p[2]/(1+p[2])).print("gamma=");det.print("Jacobian=");puts("");
 coefficient(p);
}
