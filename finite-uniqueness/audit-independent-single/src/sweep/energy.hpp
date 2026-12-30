#pragma once
#include "nonlinear.hpp"
#include "causal.hpp"
namespace sweep {
struct Row{
 I x,y;
 I norm(const Square&M)const{return M.dual(x,y);}
};
inline Row operator+(Row a,Row b){return {a.x+b.x,a.y+b.y};}
inline Row operator-(Row a,Row b){return {a.x-b.x,a.y-b.y};}
inline Row operator*(I a,Row b){return {a*b.x,a*b.y};}
struct Slice{
 I q,a,w;int j,k;
 Square raw;
 Row B,Y,Xr,Xd,Vr,Vd;
};
inline Slice build(int j,int k,Model m,Measure l,Measure b,Frame::Field mu,I w,I cost,I Y){
 I q=m.q,Z=q+m.a;
 Poly::tr={0,l.tau};Poly t(0,1,0,0);
 I d=m.a/Z;d.cut(join(I(m.a.l)/(m.a.l+I(q.h)),I(m.a.h)/(m.a.h+I(q.l))));
 Parts p(Z,d,I(0,l.tau));
 I K=m.K,U=m.U;
 m.U=m.K=0;
 auto f=iu(m,t);auto z=iu(m,I(0));Remainder o(q,m.a,d,m.D,m.Dp);
 Slice h{};
 h.q=q;h.a=m.a;h.w=w;h.j=j;h.k=k;
 auto V=[&](int a){return p.value(a,l,Y,true,K,U);};
 I e=I((cost/sq(1-m.a)).l);
 h.raw={e+o.E1+l.apply(o.E)+V(2),e+o.G1+l.apply(o.G)+V(3),e+o.H1+l.apply(o.H)+V(4)};
 I r0=Z*z.I0.dt-z.I0.f;
 h.Xr={r0-K*(1+Z)+U*(1-2*d),r0-q*(Z*z.U0.dt-z.U0.f)+K*(Z*(d-2)-1)-U};
 for(int a=0;a<2;a++){
   I v=(K*p.curv[a][0]+U*p.invZ*p.curv[a][1])*p.den4;
   (a?h.Xd.y:h.Xd.x)=(a?q*f.U0.dtt.eval():I(0))-f.I0.dtt.eval()-v;
 }
 h.Y={b.apply(o.I0)+p.value(0,b,1,false,K,U),
      b.apply(o.J)+p.value(1,b,1,false,K,U)};
 auto response=[&](I U,I D){
  Remainder g(q,m.a,d,D,0);
  return Row{g.I1+l.apply(g.I0)+p.value(0,l,Y,true,0,U),g.J1+l.apply(g.J)+p.value(1,l,Y,true,0,U)};
 };
 h.Vr={p.value(0,l,Y,true,0,1),p.value(1,l,Y,true,0,1)};
 h.Vd=response(0,ball(1));
 h.B=response(mu.R,mu.D);
 return h;
}
inline bool square_off(I&ar,I br,I ae,I &sec,I &tg){
   if(ar.l<=0)return false;
   sec=ae-sq(br)/ar;tg=br/ar;
   if(sec.l<=0)return false;
   if(br.h<0){
      I g=br.l/ar.l;
      double scale=1-br.wid()/(2*std::abs(br.l))-.001;
      if(scale>.6&&scale<1){
         I keep=ar.l*scale;
         if(keep.l>0&&keep.h<ar.l){
             I h=ae-keep*sq(g)-sq(br-keep*g)/(ar-keep);
             if(h.l>0){ar=keep;sec=h;tg=g;}
         }
      }
   }
   return true;
}
struct Ledger{
 Corridor &c;
 int n;
 std::vector<std::vector<Slice>> spans;
 I rr,re,ee,Tr,Te,cr,ce;
 int verbose;
 double det=1,score=-1.e9;
 double bias=1.34,lip=.52,curve=4;
 Ledger(Corridor &x,int v=0):c(x),n(c.n),spans(n),verbose(v){
   I r=c.r,Q=c.Q,C=c.C,d=c.d,h=c.h,Ch=c.Ch,t=r/(1+r),b=c.hzero;
   I M=c.K-d/r,N=1+Q-r*h;
   Tr=-Ch*t-N*C/r;Te=Ch+C*b;
   cr=-C*t-r*M;ce=C-1;
   rr=Ch*(sq(t)-inv(sq(1+r)))+N*(d/sq(r)+2*C/(1+r))-(h-N)*M;
   re=-Ch*t-N*ce/r+M+b*cr;
   ee=Ch-c.last[0].R/sq(Q)+2*b*ce;
 }
 void make(int parts,bool split=false){
   for(int j=0;j<n;j++){
     auto&x=c.cell[j];
     for(int i=0;i<parts;i++){
       I full=c.p*x.u;
       I a=cap(full,full.l+(I(full.h)-full.l)*I(i,i+1)/parts);
       I w=x.u;
       if(!w.low((a/c.p.h).l)||(c.p.l>0&&!w.high((a/c.p.l).h)))continue;
       I q=x.q,y=c.A*(1-x.t)-a;
       if(!y.low(0))continue;
       I z=cap(q+a,c.Q-y);
       int k=c.index((x.t+a/c.A).h);
       auto l=c.law(z,y,false),b=c.law(z,y,true);
       for(int s=0;s<=(int)split;s++){
         I R=split?I(s?x.cost.R.h:x.cost.R.l):x.cost.R;
         spans[j].push_back(build(j,k,{q,a,c.K,R,x.cost.D,x.d1,x.d2},l,b,x.unit,w,c.Ch,y));
       }
     }
   }
 }
 enum Id{LL,BB,DR,DD,VR,VD,JR,JE,UR,UD,Count};
 using Totals=std::array<I,Count>;
 bool run(double lambda,double margin=0,double kappa=4,double L=.50,double k0=60){
   det=1;score=-1.e9;
   I p=c.p,Ch=c.Ch,C=c.C,h=p*lambda;
   I ar=rr-2*h*Tr+Ch*sq(h)-margin,ae=ee+2*h*Te+Ch*sq(h)-margin,br=re+h*(Tr-Te)-Ch*sq(h);
   ar=ar+L*p*c.c.U/sq(c.r);ae=ae-p*c.c.V*(kappa*cube(c.A)+L*inv(1+k0*sq(c.A)))/sq(c.Q);
   br=br-p*bias/c.r;
   ae=ae+2*p*(bias+lip*c.A+curve*sq(c.A))/c.Q;
   if(verbose){ar.print("rr");br.print("re");ae.print("ee");puts("");}
   I sec,tg;
   if(!square_off(ar,br,ae,sec,tg))return false;
   I tr=Tr-h*Ch,te=Te+h*Ch,dr=cr-h*C,de=ce+h*C;
   std::vector<Totals> bounds(n);
   Causal flow(c);
   std::vector<std::array<I,2>> out;
   for(int j=0;j<n;j++)for(auto&s:spans[j]){
      I Z=s.q+s.a;
      I d=c.A*c.cell[j].t,t=d+s.a;
      I theta=-kappa*cube(t)-L*inv(1+k0*sq(t));
      I deriv=-kappa*(sq(d)+d*t+sq(t))+I(L)*k0*(d+t)/((1+k0*sq(t))*(1+k0*sq(d)));
      Square M=s.raw;
      M.e=M.e-margin-s.a*theta/sq(Z);M.g=M.g-margin-theta/Z;M.h=M.h-margin-deriv;
      double z=M.e.l>0&&M.h.l>0?(1-sq(M.g)/(I(M.e.l)*M.h.l)).l:-1000;
      det=min(det,z);
      if(!M.ok()){
        if(verbose){
         s.q.print("q");s.a.print("a");M.e.print("e");M.g.print("g");M.h.print("h");printf("fail det=%g\n",det);
        }
        return false;
      }
      I l=inv(1-s.a)-lambda*inv(s.w);Row L{l,l};
      Row R=tr*L+dr*s.B,E=(te-tg*tr)*L+(de-tg*dr)*s.B+s.Y;
      E.x=E.x-(bias+lip*t+curve*sq(t))/(s.w*Z);
      E.y=E.y-(lip+curve*(t+d))/s.w;
      Totals h{};
      h[LL]=L.norm(M);h[BB]=s.B.norm(M);h[DR]=s.Xr.norm(M);h[DD]=s.Xd.norm(M);
      h[VR]=s.Vr.norm(M);h[VD]=s.Vd.norm(M);
      h[JR]=R.norm(M)/ar;h[JE]=E.norm(M)/sec;
      flow.scatter(j,s.k,flow.next(j,s.q,s.a,h[DR],h[DD]));
      out.push_back({h[VR],h[VD]});
      for(int t=0;t<UR;t++)h[t]=h[t]*s.a;
      I tau=c.tau(c.A*(1-c.cell[j].t));
      h[UR]=2*s.a*Column::rate(1-tau);h[UD]=s.a*(s.q+s.a*.5);
      for(int k=j;k<=s.k;k++)for(int t=0;t<Count;t++)
        bounds[k][t].h=max(bounds[k][t].h,h[t].h);
   }
   Totals sum{};int m=0;
   for(int j=0;j<n;j++){
      const auto&B=bounds[j];I dx=c.length(j);
      for(int k=0;k<Count;k++)sum[k]=sum[k]+dx*B[k].h;
      if(!flow.advance(j))return false;
      for(auto &s:spans[j]){
        auto v=out[m++];
        flow.output(j,s.k,s.a,v[0],v[1]);
      }
   }
   I bulk=2*C*root(sum[LL]*sum[BB]),carry=flow.bound();
   I S=1-(sum[JR]+sum[JE]+bulk+carry);
   score=S.l;
   if(verbose){
    for(int j=0;j<UR;j++)printf("n%d=%.5g ",j,root(sum[j]).h);
    printf("det=%.6g J=%.6g bulk=%.6g carry=%.6g score=%.6g\n",det,(sum[JR]+sum[JE]).h,bulk.h,carry.h,score);
   }
   return score>0;
 }
};
}
