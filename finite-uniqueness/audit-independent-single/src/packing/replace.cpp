// Theorem 53, R < 68 d/25. See BOX.md for the two trial distributions.
// Only the four parameters A,u,R,p are bisected recursively.
#include "interval.hpp"
struct Region { I A,u,R,p; };

struct Test {
 int j=1, depth=0;
 long nodes=0,live=0,leaves=0,tails=0,late=0;
 mutable long tests=0;
 double K,cmin,dmin,zmax,amax,amin,cap,Dmax,slope,plain,ratio;
 I V,R;
 I ch,br;
 // Lower bounds on the net benefit required by the one- and two-cost trials.
 double lower(double R1,double zl,double wl,double d,double c,double eta)const{
   I s=(I(R1)-d)*eta;
   if(s.l<=0||s.h>=1||R1<=s.h)return 0;
   I cost=I(R1)*s/(1-s),n=1-(I(d)+c*cost)/(I(R1)-s);
   I val=s*(wl+pospart(I(zl)-R.h))*n-c*cost*(1+I(wl));
   double best=(n.l>0 && (s*n-c*cost).l>0)?val.l:0.;
   if(j>1){
      // root purchase t, with two equal profit widths at the actual end R
      I t=(I(R1)-d)*.5625;
      if(t.l>0&&t.h<1.&&t.h<R1){
       I h=t*.5; // hazard
       I cc=(R- (1+R)*t*.25)*t/sq(1-h);
       I e1=pospart(1-(I(d)+c*cc)/(I(R1)-t));
       I e2=pospart(1-(I(d)+c*cc)/(I(R1)-h));
       I P=pospart(I(zl)-R.h);
       I v=h*((I(wl)+(1-h)*P+h)*e1+(I(wl)+P)*e2)-cc*c*(1+I(wl));
       if((h*(e1+e2)-c*cc).l>=0)best=max(best,v.l);
      }
   }
   return best;
 }
 // Upper bound, maximized explicitly over the paid length.
 double pack(I X,double zh,double minD,double minC,double wl)const{
   ++tests;
   if(X.l>=zh)return 0;
   I h=I(zh)-X.l;
   need(h.l>0,"positive range");
   I ZC=I(minC)*(1+I(wl));
   double A=(1-I(minD)/X.h-ZC*X.l/h).h;
   if(A<=0)return 0;
   // bound A with tangent at centered X
   I d=minD;I z=zh,xx=X.mid();
   if(xx.h<zh){
    I H=z-xx;
    I B=1-d/xx-ZC*xx/H+(d/sq(xx)-ZC*z/sq(H))*(X-xx);
    A=min(A,B.h);
   }
   if(A<=0)return 0;
   double lam=(I(j==1?2:.5)/h).l;
   I eta=sq(pospart(I(X.h)-d))/(4*d*I(X.h));
   double b=(j==1? ZC*(z+X.l)/sq(h)+minC/h
                  :ZC*(5*I(X.l)/6)/sq(h)+pospart(I(minC)-eta)/h).l;
   if(b<=0)fail("b");
   I B=b, L=lam,D=B+L*A;
   I tstar=I(A)/(D+root(B*D));
   I tmax=(I(R.h)-X.l)*j;
   if(tmax.h<=0)return 0;
   if(tmax.h>=tstar.l)return (sq(I(A))/sq(root(B)+root(D))).h;
   I t=tmax.h;
   return (t*(I(A)-t*B/(1-L*t))).h;
 }
 double update(I z, double d,double c,int nx)const{
   double v=0;
   if(d>=R.h)return 0;
   double last=d,wl=(I(z.l)/amax).l;
   for(int i=1;i<=nx;i++){
     double e=i==nx?R.h:std::clamp(d+(R.h-d)*i/nx,last,R.h);
     v=max(v,pack(I(last,e),z.h,d,c,wl));
     last=e;
   }
   return v;
 }
 bool zblock(I z,int nx){
   ++tails;
   I w=z/I(amin,amax);
   I D=dmin;
   I u=z.h;
   I V0=V.l;
   I cz=I(cmin)*(1+I(w.l));
   I p=D/u;
   I a=1-p-2*root(p*cz);
   if(a.h<=0)return true;
   I base1=slope*z;
   I base2=I(Dmax)+(1-I(Dmax)/zmax-I(plain))*z;
   double slack=min(base1.h,base2.h);
   double bonus=(a*pospart(I(R.h)-dmin)*j).h;
   if((I(slack)+bonus).h<dmin)return true;
   ++live;
   double val=update(z,dmin,cmin,nx);
   if(val<=0)return true;
   if((I(slack)+val).h<dmin)return true;
   ++late;
   // refine d,c via flow
   double dplus=min(R.h,(I(slack)+val).h);
   I u0=ch*z,u1=I(Dmax)+(1-I(Dmax)/zmax-I(br))*z;
   I d1=(I(min(u0.h,u1.h))+val)/(1+I(w.l));
   dplus=min(dplus,d1.h);
   double cplus=((I(cap)+I(val)/w.l)/(V0+I(ratio)/w.h)).h;
   if(dplus<dmin||cplus<cmin)return true;
   auto solve=[&](double dh,double pv)->bool{
     double wl=w.l;
     double X=lower(R.l,z.l,wl,dh,cplus,.4375);
     if(pv<=0||X>pv)return true;
     if(nx>=4 && lower(R.l,z.l,wl,dh,cplus,.1875)>pv)return true;
     return false;
   };
   if(solve(dplus,val))return true;
   if(nx<=1)return false;
   double dl=dmin;
   for(int i=1;i<=min(nx,16);i++){
     double dh=i==min(nx,16)?dplus:std::clamp(dmin+(dplus-dmin)*i/min(nx,16),dl,dplus);
     if(!solve(dh,dl==dmin?val:update(z,dl,cmin,nx)))return false;
     dl=dh;
   }
   return true;
 }
 bool check(Region r){
  auto [A,u,R0,p]=r;
  R=R0;V=1+R;
  I h=I(p.l)/(1-j*I(p.l));
  K=((101+89*I(p.h))/25).h;
  I a=A*(1-u);amin=a.l;amax=a.h;
  auto c0=[&](double A){
     I x=h*A;
     return expI(I(A)*(1+x*(.5+x*(I(1)/3+x*(.25+x/5)))));
  };
  auto base=[&](double A,double R,double u){
    I L=logI(1+I(A)*(1-I(u))/(I(R)+u));
    I x=h*L;
    I t=1;
    for(int i=6;i>=2;--i)t=1+x*t/i;
    return L*t;
  };
  double C=c0(A.l).l;
  if((V*C-a*(I(K)+1)).l>0)return true;
  double delta=((I(C)-1)*(1+I(R.l))-A.l+A.l*I(u.l)).l;
  cmin=(I(C)/K).l;
  dmin=max((I(delta)/K).l,(I(R.l)*25/68).l);
  ratio=(I(delta)/C).l;
  need(dmin>0&&cmin>.25&&ratio>0&&K<4.55,"bounds");
  if(dmin>=R.h)return true;
  zmax=(I(A.h)*(1-I(u.h))/base(A.h,R.h,u.h)).h;
  double zl=max(R.l,(I(dmin)*sq(root(I(cmin))+root(1+I(cmin)))).l);
  if(zl>=zmax)return true;
  I J=sq(I(A.h))/4-I(R.l)*A.h*.5+sq(I(R.l))*.5*logI(1+I(A.h)/R.l);
  I gain=J/A.h;I beta=(1-2*h)/(1-h);
  gain=beta*pospart(gain-h*.1875*sq(pospart(I(A.l)-R.h))/I(A.h));
  I penalty=u.l*(I(R.l)+u.l*(1+I(A.h)))/(I(R.l)+A.h+u.l);
  // beta >= 3/4 for either number of missing ranks.
  double loss=max(penalty.l,(I(.375)*u.l).l);
  double Bdiv=(A.h<.8?(c0(A.h)/A.h):I(2.71)).l;
  I U=1+gain-I(loss);
  slope=((U-I(Bdiv)*(1+I(R.l))/K)/(1-u)).h;
  plain=(I(Bdiv)*(1+I(R.l))/(1-I(u.l))/K).l;
  Dmax=(I(R.h)+u.h+A.h*(1-I(u.h))).h;
  cap=(U*A.h).h;
  ch=(U-(I(V.l)/A.h+1-I(u.h))/K)/(1-u);
  br=(1+I(V.l)/amax)/K;
  for(int i=0;i<2;++i){
   I c=I(cmin)*(1+I(zl)/amax);
   zl=max(zl,(dmin*sq(root(c)+root(1+c))).l);
  }
  if(zl>=zmax)return true;
  I z(zl,zmax);
  if(zblock(z,1))return true;
  int nx=A.wid()>.04?1:A.wid()>.02?2:A.wid()>.008?4:A.wid()>.002?8:A.wid()>.0005?16:32;
  int nz=nx*2;
  double last=zmax;
  for(int i=1;i<=nz;i++){
    double zz=i==nz?zl:std::clamp(zmax-(zmax-zl)*i/nz,zl,last);
    if(!zblock(I(zz,last),nx))return false;
    last=zz;
  }
  return true;
 }
 void visit(Region r,int dep){
   ++nodes;depth=max(depth,dep);
   if(check(r)){++leaves;return;}
   if(dep>=100||nodes>60000000){
    for(auto x:{r.A,r.u,r.R,r.p})x.print();
    puts("");fflush(stdout);fail("unresolved");
   }
   I *a=&r.A;double v=a->wid();
   auto better=[&](I &x,double c){if(x.wid()*c>v){a=&x;v=x.wid()*c;}};
   better(r.u,2.);better(r.R,4.);better(r.p,1.5);
   double m=a->mid(),h=a->h;
   need(a->l<m&&m<h,"split");
   a->h=m;visit(r,dep+1);*a=I(m,h);visit(r,dep+1);
 }
 void run(int jj){
   j=jj;
   visit({I(.22,1),I(0,.52),I(.004,1.05),I(0,(I(1)/7).h)},0);
   need(nodes+1==2*leaves,"count");
   printf("j=%d nodes=%ld depth=%d z=%ld live=%ld late=%ld tests=%ld\n",j,nodes,depth,tails,live,late,tests);fflush(stdout);
 }
};
int main(){
 envcheck();
 for(int j:{1,2}){Test t;t.run(j);}
 puts("PASS both replacements 0 <= p <= 1/7");
}
