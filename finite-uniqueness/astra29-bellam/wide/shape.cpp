// Enclosures of position curvatures, including an arbitrary discrete final segment.
#include "interval.hpp"
namespace {
const I slack=I(33)/100;
I maximum(I x,I y){return I(max(x.l,y.l),max(x.h,y.h));}
I minimum(I x,I y){return I(min(x.l,y.l),min(x.h,y.h));}
I u_bound(I r,I b,I d,I K){
  I e=d*expI(-b);
  I a=e+K*b*(r*(1-b/2)+b*(.5-b/3));
  I c=e+K*b*(r+b/2)+slack*cube(b)/6;
  return {a.l,c.h};
}
I loss(I D,I Q){return minimum(D*.5,D*.5*(1+D/4)*sq(D/Q));}
I gap(I b,I q){
  auto f=[](I x,I y){return x-y*logI(1+x/y);};
  return I(max(0.,f(b.l,q.h).l),max(0.,f(b.h,q.l).h));
}
struct Zone{
 I r,A,B,D,Q,S,t,d,K,H,x;
 Zone(I rr,I aa,I frac,I kk,int mode):r(rr),A(aa),B(nonneg(aa*frac)),D(nonneg(aa*(1-frac))),Q(r+A),S(r+B),t(nonneg(logI(1+B/r))),K(kk){
  x=I(0,min({(I(37)/500).h,(D/5).h,(I(11)/10-A).h}));
  if(D.h<.3125)x.high(excess(D).h);
  auto amt=[](I r,I A,I x){return (1+r)*(expI(A+x)-1)-A;};
  double lo=amt(r.l,A.l,0).l;
  double hi=min((I(109)/25*r).h,amt(r.h,A.h,x.h).h);
  if(lo>hi||lo<=0)return;
  if(mode==0)d={lo,min(hi,amt(r.h,A.h,0).h)};
  else {
    I xl=minimum(minimum(I(37)/500,D/5),I(11)/10-A);
    if(D.l<.3125)xl=minimum(xl,excess(I(D.l)));
    xl=nonneg(xl);
    double lower=min((I(109)/25*r).l,amt(r.l,A.l,xl.l).l);
    d={max(lo,lower),hi};
  }
  I U=u_bound(r,B,d,K);
  I g=gap(D,S);
  I lower=logI(1+A/r)+K-(d+.5*slack*sq(B))/S-slack*g+U*D/(S*Q)-(K+slack*B)*loss(D,Q);
  I upper=(1+A)*(t+D/S)+K+(.5*K*sq(B)-d)/S+(K+slack*B)*g+maximum(d,U)*D/sq(S);
  H={lower.l,upper.h};
 }
};
// Z,J,D denote the sums of 1-t,t,t(1-t) excluding the root.
// For a linear combination x*N+y*U, form its three coefficients.
struct Coeff {I Z,J,D;};


struct Points{
 I q,tau,span,Z,Z1,Jbar,m,mplus,jplus;
 I e,k,w,e1,k1,w1;
 I H,V,H1,V1,beta;
 bool good=false;
 Points(const Zone&f,I v,I bb){
  auto [r,A,B,D,Q,S,T,d,K,h,x]=f;
  beta=bb;
  I y=nonneg(v*T),a=nonneg((1-v)*T);
  q=cap(S*expI(-y),r*expI(a));
  I delta=nonneg(S*(1-expI(-y))),p=nonneg(r*(expI(a)-1));
  if(!p.high(B.h))return;
  span=nonneg(D+delta);
  if(!span.high(A.h))return;
  Jbar=I(0,gap(span,q).h);
  I logg=nonneg(y+logI(1+D/S));
  tau=nonneg(1-expI(-span-x));
  I zlo=(1-tau)*logg,zhi=y+D/S;
  m=I(logg.l,zhi.h);
  zlo=maximum(zlo,logg-Jbar);
  Z1=I(zlo.l,zhi.h);
  auto rad=[](I v){return 1-(1+v)*expI(-v);};
  I area=S*I(max(0.,rad(y.l).l),max(0.,rad(y.h).h));
  I c=1-delta/2+sq(delta)/6-cube(delta)/24;
  I base=y-c*area;
  I mass=expI(-delta)*(1+D/S)+(1+Q)*base;
  I edge=(1+q)*mass-1-Q;
  zhi=minimum(edge,(1+span)*zhi);
  if(zhi.h<zlo.l)return;
  Z=I(zlo.l,zhi.h);
  mplus=I(0,nonneg(minimum(Jbar*m,mass-1-logg)).h);
  jplus=I(0,min(Jbar.h,(tau*mplus).h));
  I Uq=u_bound(r,p,d,K);
  k=K;
  I P=expI(-p);
  k1=I(((K+d*a)*P).l,min((K+slack*p).h,(K*P+d*a).h));
  e1=d/q;w1=2*e1;
  I lo=d*P+K*p*(r*(1-p/2)+p*(.5-p/6));
  I hi=d*P+K*p*(r+.5*p);
  I u=I(lo.l,hi.h);
  e=u/q;
  if(!e.high((I(109)/25).h)||!e1.high((I(109)/25).h))return;
  w=K+e;
  V1=Uq/sq(q);H1=h;
  V=((1-beta)*u+beta*I(-slack.h,K.h)*cube(p)/6)/sq(q);
  I U=u_bound(r,B,d,K);
  I g=gap(D,S);
  I lower=(1-beta)*(logI(1+A/r)+K-d/S)-slack*(.5*sq(B)/S+g)
         +pospart((1-beta)*U-beta*K*cube(B)/6)*D/(S*Q)-K*loss(D,Q);
  I upper=(1+A)*(T+D/S)+(1-beta)*(K-d/S)+.5*K*sq(B)/S+(K+beta*slack)*g+U*D/sq(S);
  H=I(lower.l,upper.h);
  good=true;
 }
 I bounds(Coeff f,int j)const{
  I z=j==0?Z:j==1?Z1:mplus;
  I t=j==2?jplus:Jbar;
  I b=f.J+f.D*I((1-tau).l,1);
  I out=f.Z*z+b*t;
  // A separate estimate from D<=tau Z.
  out=cap(out,(f.Z+f.D*I(0,tau.h))*z+f.J*t);
  if(!j){
    I m0=b/(1+q);
    out=cap(out,(f.Z-q*m0)*z+m0*span);
    out=cap(out,(b-(1+q)*f.Z/q)*t+span*f.Z/q);
  }else{
    I cm=j==1?m:mplus;
    out=cap(out,(f.Z-b)*z+b*cm);
    out=cap(out,(b-f.Z)*t+f.Z*cm);
  }
  return out;
 }
 I linear(I x,I y,bool hat)const{
   auto make=[&](I c,I a,I b){
      I j=y*a/q;return Coeff{x*c-y*a,j,(y-x)*b-2*j};
   };
   Coeff h=make(k1,e1,w1);
   I t=bounds(h,1);
   if(hat)return x*H1+y*V1+t;
   Coeff g=make(k,e,w);
   I v=bounds(g,0)-beta*t;
   Coeff d=make(k-beta*k1,e-beta*e1,w-beta*w1);
   v=cap(v,bounds(d,0)+beta*bounds(h,2));
   v=cap(v,bounds(d,1)+bounds(g,2));
   return x*H+y*V+v;
 }
 bool judge(bool hat,I&g,double&low)const{
   if(!good)return false;
   I h=linear(1,1,hat);
   if(h.l<=1.)return false;
   low=min(low,h.l);
   I N=linear(1,0,hat),U=linear(0,1,hat);
   g=cap(N/h-1,-U/h);
   if(N.l>0.)g.low((-I(max(U.h,0.))/(I(N.l)+max(U.h,0.))).l);
   if(U.l>0.&&N.h>=0.)g.high((-I(U.l)/(I(N.h)+U.l)).h);
   auto sharpen=[&](I b){g=cap(g,b+linear(-b,-1-b,hat)/h);};
   sharpen(-.65);
   sharpen(-.9);
   return true;
 }
};

struct Proof{
 I K,beta;
 long long nodes=0,reject=0,pass=0,work=0,cells=0;
 int peak=0,deep=0;
 double hl=1e15,gm=1e15;
 bool test(I r,I A,I f,int n,bool debug=false){
   double h=1.e25,gap=1.e25;
   for(int mode=0;mode<2;mode++){
   Zone z(r,A,f,K,mode);
   if(z.d.l<=0)return false;
   I s=I(1)/n;
   I y[2]={0,0},p[2]={1,1};
   if(debug){r.print("r");A.print("A");f.print("f");z.H.print("H");z.d.print("d");z.t.print("T");puts("");}
   for(int i=0;i<n;i++){
     work++;
     I v=I(i,i+1)/n;
     Points pt(z,v,beta);
     for(int j=0;j<2;j++){
       I g;
       if(!pt.judge(!j,g,h)){
          if(debug){
            auto o=pt;
            printf("fail enclosure at %d j%d ",i,j);
            o.H.print("H");o.V.print("V");o.Z.print("Z");o.Jbar.print("J"); puts("");
          }
          return false;
       }
       I c=(.25-sq(I(g.mag())))*sq(z.t);
       I x=sq(s)*c;
       if(x.mag()>.5)return false;
       I a0(.9,1.1),b0=a0;
       for(int k=6;k>=1;k--){a0=1+a0*x/((2*k-1)*(2*k));b0=1+b0*x/((2*k+1)*(2*k));}
       I u=a0*y[j]+s*b0*p[j],w=a0*p[j]+s*c*b0*y[j];
       if(u.l<=0)return false;
       I zeta=w/u;
       I m=zeta-z.t*(.5+g);
       if(i)m=hull(m,p[j]-z.t*(.5+g));
       if(debug&&(i%10==0||m.l<=0||i+1==n)){
          printf("%3d j%d ",i,j);g.print("g");m.print("m");puts("");
       }
       if(m.l<=0)return false;
       gap=min(gap,m.l);
       y[j]=1;p[j]=zeta.l;
     }
   }
   }
   hl=min(hl,h);gm=min(gm,gap);cells+=2*n;peak=max(peak,n);
   return true;
 }
 void box(I r,I A,I f,int depth=0){
   nodes++;deep=max(deep,depth);
   if(A.h<(I(63)/200+r/2).l||A.h<(I(27)/100+I(73)/100*r).l||
      ((1+I(r.h))*(expI(A.l)-1)-A.l-I(109)/25*r.h).l>0){
      reject++;return;
   }
   double u=r.wid()/r.l,v=A.wid()/A.l,w=f.wid()/(f.l+r.l/A.h);
   double mx=max({u,v,w});
   int n=12;
   if(mx<.12)n=20;
   if(mx<.06)n=32;
   if(mx<.03)n=48;
   if(mx<.015)n=64;
   if(mx<.0075)n=96;
   if(mx<.00375)n=144;
   if(mx<.001875)n=224;
   if(mx<.00093)n=320;
   if(mx<.00045)n=512;
   if(mx<.8&&test(r,A,f,n)){pass++;return;}
   if(depth>48){
     test(r,A,f,n,true);std::fflush(stdout);fail("shape comparison");
   }
   auto split=[](I x,int k){return k?I(x.mid(),x.h):I(x.l,x.mid());};
   for(int i=0;i<2;i++)box(u==mx?split(r,i):r,v==mx&&u!=mx?split(A,i):A,w==mx&&u!=mx&&v!=mx?split(f,i):f,depth+1);
 }
 void run(){
   for(int i=0;i<8;i++){
    auto knot=[](int j){return j==0?(I(9)/500).l:j==8?41./128:double(j)/32;};
    box(I(knot(i),knot(i+1)),I((I(7)/20).l,(I(11)/10).h),I(0,1));
    printf("band %d boxes %lld kept %lld work %lld peak %d depth %d\n",i+1,nodes,pass,work,peak,deep);std::fflush(stdout);
   }
   need(nodes+8==2*(reject+pass),"binary split");
   printf("PASS shape K %.8f beta %.8f boxes %lld excluded %lld kept %lld depth %d peak %d cells %lld work %lld h %.12g gap %.12g\n",K.mid(),beta.mid(),nodes,reject,pass,deep,peak,cells,work,hl,gm);
 }
};
}
int main(int argc,char**argv){
  envcheck();int opt=argc>1?atoi(argv[1]):0;
  int scale=argc>2?atoi(argv[2]):250;
  need(opt>=0&&opt<=2&&scale>=0&&scale<=330,"usage [0..2] [beta_milli]");
  need(excess(.3125).h<.0625,"excess");
  for(int k=1;k<=2;k++)if(!opt||opt==k)
    Proof{k==1?I(403)/100:I(109)/25,I(scale)/1000}.run();
}

