// Seller perturbations. See tilt/TAIL.md. Forked from ../plateau.cpp.
// Unordered suffix, positive canonical score at the first cutoff.
#include "interval.hpp"

using Box = std::array<I,4>;  // A,r,u,H
struct Report {
 long long outer=0, leaves=0, inside=0, prefix=0, early=0;
 int depth=0;
} stats;
static int countCap;  // 0 means no bound on the number of positive costs
static double capK;
static I gainFactor, eps;
static I beyond(I H) {return H-eps*(1+H);} // lower coefficient of a suffix displacement
// C and d in State include the SAME perturbation to the cost mean.

// (1/2) integral of p^2/(r+p) from 0 to b, and a logarithmic increment.
static I primitive(I b,I r) {
 return sq(b)/4-r*b/2+sq(r)*logI(1+b/r)/2;
}
static I gainCorrection(I b,I u,I r) {
 return gainFactor*(primitive(b.h,r.l)-primitive(u.l,r.l));
}
static I inc(I q,I w) {return logI(1+w/q);}

struct State {
 I A,r,u,H,C,d,G,a,K,e,delta,Z;
 double gap;  // upper bound on 1-Y_m/x
 I survival() const {
  // (C2) gives 1-T >= (1+H)/(1+K+H). The normalized distance is divided by x.
  return (1+r)*(1+I(H.l))/(1+I(capK)+I(H.l));
 }
 bool flow() {
  I R=r+u, f=a-R*H+sq(u)/r;
  if(!e.high((a-r*H).h)||!e.low(((G-a)/A).l)||!e.low((f/(1-u)).l))return false;
  if(!e.low(((G-R*H+sq(u)/r)/(1+A)).l))return false;
  I den=1-u-sq(u)/r;
  if(den.l>0&&!e.high((f/den).h))return false;
  return true;
 }
 bool first() {
  // Fixed R=r+u. The inverse formula increases with e.
  I R=r+u, z=Z*(1+ball(eps.h))/((1+r)*(1-u));
  I theta=sq(r/(r+u*survival()/(1-u)));
  if(!delta.low((sq(r)*((1+I(e.l))/R-z)/(1+e.l*theta)).l))return false;
  if(!delta.high((sq(r)*((1+I(e.h))/R-z)/(1+e.h*sq(r/R))).h))return false;
  return true;
 }
 bool initial(Box b) {
  A=b[0]; r=b[1]; u=b[2]; H=b[3];
  if(!u.high(A.h)||!H.high((A/r).h)||!H.low((u/r).l))return false;
  I rem=pospart(A-u), cost=excessPoint(u.l), ss=sq(I(u.l));
  if(countCap) {
   int n=countCap;
   I avg=I(A.l)/n;
   cost=I(max((n*excess(avg)).l,(cost+(n-1)*excess(nonneg(rem/(n-1)))).l));
   ss=I(max((I(A.l)*avg).l,(ss+sq(rem)/(n-1)).l));
  }
  I B=expI(A.l+cost);
  if(B.l>2.719)return false;
  C=I(((1-eps)*(1+r)*B).l,100);
  if(!H.high((I(capK)/(C/(1+eps)-1)-1).h))return false;
  d=I(((1-eps)*max((sq(A)/2).l,((1+I(r.l))*(B-1)-A.l).l)).l,100);
  if(!d.high((capK*r).h))return false;
  G=I(0,min((A+gainCorrection(A,u,r)).h,(A+(sq(A)-ss)/4).h));
  a=I(0,A.h);
  if(!a.low(max({u.l,(r*H).l,(C/(1+I(capK))).l})))return false;
  K=I(.2,capK);
  e=I(0,rem.h);
  delta=I(0,r.h);
  Z=I(0,2000);
  gap=1;
  for(int iter=0;iter<6;++iter) {
   gap=min(gap,(1-C/(1+eps)*(1+I(H.l))/(I(capK)+1+I(H.l))).h);
   if(gap<0)return false;
   if(!d.cut(C-1-r-a)||!d.high(((capK*G-1-r-a)/(1+H)).h))return false;
   if(!C.cut(1+r+a+d)||!C.high(((capK*G+(1+r+a)*H)/(1+H)).h))return false;
   if(!a.cut(C-1-r-d)||!a.low((((1+H)*C-capK*G)/H-1-r).l))return false;
   I den=C+d*H;
   if(!G.low(max(a.l,(den/capK).l))||!K.low((den/G).l))return false;
   if(!H.high(((capK*G-C)/d).h))return false;
   I R=r+u;
   if(!H.low((u/r+inc(R+gap,pospart(a-u))+u*e/R).l))return false;
   if(!flow())return false;
   if(!delta.cut(d/K)||!Z.cut((C/K)*(1+H)))return false;
   if(!Z.cut((G-delta*H)*(1+H))||!Z.cut(((1+r+a)/K+delta)*(1+H)))return false;
   if(!first()||!d.cut(delta*K))return false;
   double denom=(G-delta*(1+H)).h;
   if(denom<=0||!K.low(((1+r+a)/denom).l))return false;
  }
  if(!r.low((d/capK).l)||!r.high((a/H).h))return false;
  return A.low(a.l)&&A.high((logI(C/((1-eps)*(1+r)))-excess(u)).h);
 }
 // A necessary inequality for the part following the first drop.
 // The actual width is in P. Only this test may move the split to p<=P.
 bool suffix(I P) {
  I p=P.l, D=r+p;
  I su(min(p.l,u.l),min(p.l,u.h)), b=pospart(a-p);
  I hp=su/r+inc(r+su,pospart(p-su));
  I h=gainCorrection(p,su,r);
  I F=Z/(1+H), thin=beyond(H);  // C/K and (6) with smaller H
  if((D*(thin/K+F/a)-p-(1-p)*delta/D).l>0)return false;
  if((D*(F-p-h+delta*hp)-b*(p+(1-p)*delta/D-D*thin/K)).l>0)return false;
  I L=max(0.,min((1-p).l,((1+D)*D/(r+a+gap)).l));
  // Substitution of capK gives n0-n1*delta <= 0.
  I n0=(D+L)*((1+r+p)/capK-p-h)+b*((D*(1+thin)+L)/capK-p-L);
  I n1=(1-p-L)*b/D-(D+L)*(1+hp);
  if((n0-n1*delta).l>0)return false;
  if(n1.l>0&&!delta.low((n0/n1).l))return false;
  if(n1.h<0&&!delta.high(((-n0)/(-n1)).h))return false;
  for(int iter=0;iter<2;++iter) {
   I v=p+L+(1-p-L)*delta/D-(D*(1+thin)+L)/capK;
   I g=(1+r+p)/capK-p-h+delta*(1+hp);
   if(v.l>0&&!b.low(((D+L)*g/v).l))return false;
   if(!a.low((p+b).l))return false;
   double den=(b*(p+L)+delta*n1+(D+L)*(p+h)).h;
   if(den<=0||!K.low((((D*(1+thin)+L)*b+(D+L)*(1+r+p))/den).l))return false;
   if(!F.high((p+h-delta*hp+b*(p+L+(1-p-L)*delta/D-D*thin/K)/(D+L)).h))return false;
   if(!F.cut((1+r+a)/K+delta)||!F.cut(G-delta*H)||!Z.cut(F*(1+H)))return false;
   if(!flow()||!first())return false;
  }
  return true;
 }

 bool prefix(I P) {
  ++stats.prefix;
  if(!P.low(u.l)||!P.high(a.h)||!u.high(P.h)||!a.low(P.l))return false;
  I R=r+u, D=r+P, w=pospart(P-u), b=pospart(a-P);
  I extra=inc(R,w)+inc(D+gap,b);
  I hmin=u/r+extra+u*e/R;
  if(countCap)hmin=hmin+sq(extra)/(2*(countCap-1));
  if(!H.low(hmin.l)||!suffix(P))return false;
  double sigma=survival().l;
  if(D.h>=1||P.h>=.33||sigma<=P.h*.5)return true;
  double f=sigma>.667?1.:(I(4)/(27*sq(I(sigma))*(1-I(sigma)))).h;
  // P>0 in the problem. The enclosure also handles the face P.lower=0.
  auto share=[&](I t){return P.l==0 ? I(0,1) : cap(t/P,I(0,1));};
  I V=share(w), U=share(u), upperZ=Z*(1+eps);
  I gamma=pospart((1-P+u)*u*(R-delta));
  I dl=pospart(delta-.4*cube(P));
  I left=(delta+dl*b)/(r*D)+gamma*V/(R*D)+dl*V*u/sq(R);
  left=left+u*U*(delta/(sq(r)*R)-dl*b/(r*sq(R))-upperZ/(1-u));
  left=left-w*V/(1-w)*pospart(upperZ-delta*(1-b)/cube(D));
  I hbar=H-u/r-u*e/R-w*V/(2*D);
  I loss=pospart(2*f*P-1)*pospart(a-r*H);
  if((left-hbar-loss-upperZ).l>0){++stats.early;return false;}
  return true;
 }
 bool any(I P,int depth) const {
  State local=*this;  // No contractions propagate from one prefix interval to another.
  if(!local.prefix(P))return false;
  if(depth==0)return true;
  double mid=P.mid();
  return any({P.l,mid},depth-1)||any({mid,P.h},depth-1);
 }
 bool possible(Box b,int level) {
  if(!initial(b))return false;
  ++stats.inside;
  I beta=beyond(H)/capK;
  I limit=2*(1+r)*delta/(r+root(sq(r)+4*beta*(1+r)*delta))-r;
  double hi=min(a.h,limit.h);
  return u.l<=hi && any({u.l,hi},level);
 }
};

static int widest(const Box& b,double &width) {
 const double scale[]={1.,2.,1.,.115};
 int idx=0; width=0;
 for(int k=0;k<4;++k) {
  double w=b[k].wid()*scale[k];
  if(w>width){width=w;idx=k;}
 }
 return idx;
}
static void cover(Box b,int depth) {
 ++stats.outer;
 stats.depth=max(stats.depth,depth);
 double w;
 widest(b,w);
 int level=w>.03?1:w>.01?2:w>.005?4:w>.002?6:w>.0001?8:14;
 State s;
 if(!s.possible(b,level)){++stats.leaves;return;}
 b={s.A,s.r,s.u,s.H};
 int split=widest(b,w);
 if(depth>=90||w<1.e-7||stats.outer>40000000) {
  for(I t:b)t.print();
  std::puts("");std::fflush(stdout);fail("unresolved economic box");
 }
 Box right=b;
 double mid=b[split].mid();
 right[split].l=b[split].h=mid;
 cover(b,depth+1);cover(right,depth+1);
}
int main() {
 envcheck();
 eps=I(1)/50000;
 for(int n:{8,11,0}) {
  countCap=n;
  capK=(I(n==8?455:n==11?444:436)/100).h;
  gainFactor=n?I(n-2)/(n-1):I(1);
  stats={};
  cover({I(.25,1),I(.006,4),I(0,.64),I(.18,18)},0);
  need(2*stats.leaves==stats.outer+1,"binary tree");
  std::printf("PASS tilted k=%s outer %lld leaves %lld depth %d initial_survivors %lld prefix %lld early %lld\n",
              n==8?"8..9":n==11?"10..12":"13+",stats.outer,stats.leaves,stats.depth,
              stats.inside,stats.prefix,stats.early);
  std::fflush(stdout);
 }
}
