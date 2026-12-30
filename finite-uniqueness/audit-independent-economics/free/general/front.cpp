// First strict fall of the high profit. All tests are necessary, or
// evaluate a lower bound for the improving one-sided variation.
#include "arithmetic.hpp"
#include <chrono>
using namespace cert;
namespace front {
using std::array;
const I low(0,inf);
inline bool le(I&x,I y){x.h=min(x.h,y.h);return !x.empty();}
inline bool ge(I&x,I y){x.l=max(x.l,y.l);return !x.empty();}
inline I floorpos(I x){return I(max(0.,x.l),max(0.,x.h));}
inline I atmost(I x,I y){return {min(x.l,y.l),min(x.h,y.h)};}
inline I atleast(I x,I y){return {max(x.l,y.l),max(x.h,y.h)};}
inline I maglog(I z,I R){return logi(1+z/R);}
inline I integ(I u,I z,I r){return (z*(2*u+z)-2*r*z+2*sq(r)*maglog(z,r+u))/4;}
inline I maximum_g(double a,double u,double r){
 return I(a)+integ(u,I(a)-u,r);
}
// Lower bound on B at fixed A and interval of possible first hazards.
inline I minprod(double a,I u,int m){
 if(!m)return expi(I(a)-u.l)/(1-I(u.l));
 I opt=I(a)/m;
 if(u.l<=opt.h && opt.l<=u.h)return inv(power(1-opt,m));
 I t=u.l>opt.h?u.l:u.h;
 return inv((1-t)*power(1-(I(a)-t)/(m-1),m-1));
}
// Lower bounds for log(1+z/R)/z and (x log(1+z/R)-z)/z.
struct Slopes{
  I slope,phi;
  Slopes(I z,I R){
    slope=(2/(2*I(R.h)+z.h)).l;
    if(z.h>0)slope=max(slope.l,(logi(1+I(z.h)/R.h)/z.h).l);
    phi=(I(z.l)/(2*I(R.h)+z.l)).l;
    if(z.l>0)phi=max(phi.l,((1+I(R.h)/z.l)*logi(1+I(z.l)/R.h)-1).l);
  }
};
struct Plan {
   int m; // zero means no upper bound on m
   I cap;
};
const Plan plans[]={{8,I(45437)/10000},{12,I(4433)/1000},{24,I(4313)/1000},{0,I(4181)/1000}};
struct Box{
   I A{.25,1.8},r{.006,4},u{0,.83},H{0,37},p{0,1.8};
   I D{0,4},v{.2,2},Z{0,1.8},B{1,5.56};
   I& at(int i){
     switch(i){
       case 0:return A;case 1:return r;case 2:return u;case 3:return H;
       case 4:return p;case 5:return D;case 6:return v;case 7:return Z;case 8:return B;
     }throw std::logic_error("index");
   }
   void print(){
     for(int i=0;i<9;i++)show(at(i));
     puts("");fflush(stdout);
   }
};
struct Test {
 Plan pl;
 long cnt[64]{};
 int fail(int k){++cnt[k];return k;}
 int test(Box&c,int levels){
    auto &[A,r,u,H,p,D,v,Z,B]=c;
    if(!ge(A,u)||!le(u,A)||!ge(p,u)||!le(p,A)||!ge(Z,p)||!le(Z,A))return fail(1);
    if(!le(u,p)||!le(H,A/r)||!ge(H,u/r))return fail(2);
    I cap=pl.cap;
    I B0=minprod(A.l,u,pl.m);
    if(!ge(B,B0)||!ge(v,inv(cap))||!le(B,1+cap))return fail(3);
    I C0=(1+r)*B.l;
    // delta=(1+r)(B-1)-Z. The minimal product as a function of A
    // has slope at least 1, including at a change of the minimizing u.
    I d0=atleast(sq(A)*.5,(1+r)*(B0-1)-A.l);
    I g0=maximum_g(A.h,u.l,r.l).h;
    if(!le(v,g0/(I(C0.l)+d0*H))||!le(D,r)||!ge(D,d0*v))return fail(4);
    if(!le(H,(g0-I(C0.l)*v)/D)||!ge(r,D))return fail(5);
    if(!ge(Z,atleast(r*H,C0*v/(1+v)))||!le(p,Z))return fail(6);
    I G(0,g0.h),W1(0,H.h),e1(0,Z.h),delta(d0.l,(D/v).h),C=C0;
    C.h=((1+r)*B).h;
    I W(0,H.h),e(0,Z.h);
    I z=pos(p-u);
    if(!le(z,Z-u))return fail(7);
    if(delta.empty())return fail(8);
    I R=r+u,x=r+p;
    I J=maglog(z,R);
    if(!ge(H,J+u/r))return fail(9);
    I L=Z-p;
    if(!narrow(L,low))return fail(10);
    I V,V1,N,Np,T,Hk;
    auto failset=[&](){return R.l>0&&x.l>0&&v.l>0&&r.l>0&&Z.l>0&&D.l>0&&p.h<2;};
    require(failset(),"inputs");
    for(int it=0;it<levels;it++){
      if(!ge(Z,p)||!le(Z,A)||!ge(A,Z)||!le(p,Z)||!le(u,p)||!ge(p,u))return fail(11);
      if(!narrow(z,p-u)||!narrow(L,Z-p)||!narrow(p,u+z)||!narrow(Z,L+p))return fail(12);
      R=r+u;x=r+p;
      if(!narrow(x,R+z)||!ge(H,u/r)||!le(H,Z/r))return fail(13);
      if(!narrow(C,(1+r)*B)||!narrow(delta,(1+r)*(B-1)-Z)||!narrow(delta,D/v))return fail(14);
      if(!narrow(D,v*delta)||!ge(r,D)||!le(D,r))return fail(15);
      if(!narrow(C,1+r+Z+delta)||!narrow(B,1+(Z+delta)/(1+r)))return fail(16);
      if(!narrow(G,C*v+D*H)||!ge(G,Z)||!le(Z,G))return fail(17);
      I h=1+H;
      if(!narrow(v,G/(C+delta*H))||!narrow(H,(G-C*v)/D))return fail(18);
      if(!le(D,(G-(1+r+Z)*v)/h)||!le(B,(G/v+(1+r+Z)*H)/((1+r)*h)))return fail(19);
      if(!le(delta,D/v)||!ge(Z,(1+r)*(B-1)-delta))return fail(20);
      if(!ge(Z,C*v/(1+v))||!ge(Z,r*H))return fail(21);
      if(!narrow(W1,H-u/r-I(0,(u*e1/r).h))||!narrow(e1,Z-u-R*W1))return fail(22);
      I cur=Z-R*H+sq(u)/r;
      if(!ge(e1,cur/(1-u))||!ge(e1,(G-Z)/A))return fail(23);
      if((1-u*R/r).l>0&&!le(e1,cur/(1-u*R/r)))return fail(24);
      if(!narrow(W1,(Z-u-e1)/R)||!ge(W1,H-u*(1+e1)/r)||!le(W1,H-u/r-u*e1/R))return fail(25);
      if(!narrow(H,W1+u/r+u*e1/I(r.l,R.h))||!narrow(Z,u+R*W1+e1))return fail(26);
      h=1+H;T=B*v*h;Hk=H*v;
      I rate=T/(1-u);
      // 1+e1=R*[rate +D*(1/r^2+sum w*l/z^2)].
      I a=1+e1;
      I b=inv(sq(r))+e1/I(sq(r).l,sq(R).h);
      if(!narrow(D,(a/R-rate)/b)||!ge(D,sq(r)*(inv(R)-rate/a)))return fail(27);
      if(!narrow(T,(1-u)*(a/R-D*b))||!narrow(v,T/(B*h)))return fail(28);
      if(!narrow(e1,R*(rate+D*b)-1)||!narrow(delta,D/v))return fail(29);
      J=maglog(z,R);
      if(!le(W,L/x)||!le(W,W1-J)||!narrow(e,L-x*W))return fail(30);
      if(!ge(W1,W+J)||!ge(H,W+J+u/r)||!narrow(W,(L-e)/x))return fail(31);
      I denom=1-sq(p)/(2*x);
      I n=pos(1-D/x);
      if(!narrow(n,I(0,1)))return fail(32);
      N=n;
      Np=1+v;
      if(denom.l>0)Np=atmost(Np,N/denom);
      I J2=I(max(0.,integ(u.l,z.l,r.h).l),integ(u.h,z.h,r.l).h);
      J2=atmost(J2,z*(sq(p)/x+sq(u)/R)/4);
      if(!narrow(J2,low))return fail(33);
      V1=atmost(z-D*J+Np*J2,z*Np);
      V=V1+u*pos(1-D/r);
      if(!ge(L,(C*v-V)/(1+v)))return fail(34);
      // Direct suffix profit. Apply the velocity identity only after division by L>0.
      I nbar=atleast(C*v/Z,N);
      if(L.l>0)nbar=atleast(nbar,(C*v-V)/L);
      if(nbar.l>(1+v).h)return fail(35);
      I plast=atleast(1-p,expi(pos(A-p))/B);
      I rhs=1-plast*N;
      if(rhs.h<=0)return fail(36);
      I f=nbar+Hk;
      if((x*f).l>rhs.h)return fail(37);
      I rat=f/rhs.h;
      if(!ge(W,atleast(L*rat,(C*v-V+L*Hk)/rhs.h)))return fail(38);
      if(N.l>=v.h){
         if(!ge(W,L*(1+rat)/(1+x))||!le(e,L*(1-x*rat)/(1+x))||!ge(W,e+L*rat))return fail(39);
      }
      if(!le(e,e1)||!narrow(e,L-x*W))return fail(40);
      I extra=(sq(p)-sq(u))/2;
      I coeff=A-extra/x;
      I gg=Z+J2+L*extra/x+pos(coeff)*e;
      if(!le(G,gg)||!le(G,Z+A*e1)||!ge(Z,G-J2-extra*W-A*e))return fail(41);
      if(!ge(e,(G-Z-J2-extra*W)/A))return fail(42);
      if(!ge(e1,e+(W-e)*pos(1-expi(-z))))return fail(43);
      // Removing an infinitesimal mass from the last atom bounds its profit.
      I ymin=C*v*h/(1+v*h);
      if(ymin.l>1)return fail(46);
      I y(ymin.l,1);
      if(!ge(H,maglog(Z,1+r-y))||!ge(W,maglog(L,1+x-y)))return fail(47);
      I chord=H/R-(G-R*H)/(R*(1+r+Z-y))+u*(H-W1)/(r*R);
      if(T.l>(Hk+D*chord).h)return fail(48);
      if((G+Z*Hk).l>((1+r)*D*chord).h)return fail(49);
      // Normalized form of the fundamental first-hazard identity.
      I Rf=1+u-r-Z+(2+u)*e1+h*D-2*R*T/(1-u);
      I f1=Rf/R;
      Slopes sl(z,R);
      I norm=atmost(Np,1-D*sl.slope+Np*(sq(p)/x+sq(u)/R)/4);
      if(z.l>0)norm=atmost(norm,V1/z);
      I f2=D/(R*x)-norm-Hk-W1+sl.phi;
      if(Z.h<=1)f2+=W*pos(N-norm);
      if(f1.l>0&&f2.l>0)return fail(44);
      if((u*f1+z*f2).l>0)return fail(45);
    }
    return 0;
 }
};
} // namespace front

int main(int argc,char**argv){
 using namespace front;
 require(argc>1,"scenario required");
 int id=atoi(argv[1]);require(id>=0&&id<4,"scenario");
 long limit=argc>2?atol(argv[2]):0;
 Test t{plans[id]};
 struct Job{Box c;int depth=0;};
 std::vector<Job> todo={Job{}};
 auto start=std::chrono::steady_clock::now();
 long n=0;int high=0;
 long visits[9]{};
 auto report=[&](){
   double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
   printf("case %d nodes %ld depth %d secs %.2f split",id,n,high,seconds);
   for(long a:visits)printf(" %ld",a);
   printf(" rejected");
   for(int j=0;j<64;++j)if(t.cnt[j])printf(" %d=%ld",j,t.cnt[j]);
   puts("");fflush(stdout);
 };
 while(!todo.empty()){
   auto [b,h]=todo.back();todo.pop_back();
   high=max(high,h);++n;
   if(n%1000000==0)report();
   if(limit && n>limit){report();b.print();return 2;}
   if(t.test(b,h<15?2:4))continue;
   int best=-1;double big=0;
   double unit[9]={1.7,6.0,5.,.21,3.,.75,.25,.15,.07};
   for(int i=0;i<9;i++){
      double q=unit[i]*b.at(i).width();
      if(q>big){big=q;best=i;}
   }
   if(h>=100||best<0||big<1e-8){
     report();puts("UNRESOLVED");b.print();return 1;
   }
   ++visits[best];
   Box a=b;
   double mid=b.at(best).mid();
   require(mid>b.at(best).l && mid<b.at(best).h,"division");
   a.at(best).l=mid;b.at(best).h=mid;
   todo.push_back({a,h+1});todo.push_back({b,h+1});
 }
 report();
 long rejected=0,splits=0;for(auto v:t.cnt)rejected+=v;
 for(auto v:visits)splits+=v;
 require(rejected+splits==n&&rejected==splits+1,"counts");
 printf("PASS case %d, m cap %d, leaves %ld\n",id,t.pl.m,rejected);
}
