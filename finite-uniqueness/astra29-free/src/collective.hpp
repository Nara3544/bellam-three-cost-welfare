#pragma once
#include "bound.hpp"
namespace cert {
inline I uc(double x,double Q){
 if(x>=Q)return 0;
 return expi(2*(I(x)-Q))+1+2*I(Q)-2*(1+I(x))*tab.hc(x,Q)+2*(1+I(Q))*tab.ex(2*x)*(tab.lx(2*Q)-tab.lx(2*x));
}
inline I boundU(const Env&e,I z){
 I center(uc(z.h,e.Q.l).l,uc(z.l,e.Q.h).h);
 I maxM=pos(e.Q-e.r*e.H);
 I low=2*e.A*e.ec/e.Q+4*e.am*maxM/3+(1+e.Q)*e.xi/3;
 I high=(1+e.xi)*maxM+2*e.am*(e.H-1)/3;
 return pos(center+I(-low.h,high.h)*e.B);
}
struct Square {
 I a,b,c;
 Square& operator+=(const Square &z){a+=z.a;b+=z.b;c+=z.c;return *this;}
 bool good()const{return a.l>0&&c.l>0&&(a*c-sq(b)).l>0;}
};
struct Pair{I u,v;};
inline Square sym(I k,Pair x,Pair y){return {k*x.u*y.u,k*.5*(x.u*y.v+x.v*y.u),k*x.v*y.v};}
inline Square sqr(I k,Pair x){return {k*sq(x.u),k*x.u*x.v,k*sq(x.v)};}
struct Costs{
 enum {CR,CP,BR,BP,ZZ,FY,ER,EY,N};
 std::array<double,N> w{};
 void put(int i,I a){w[i]=max(w[i],a.h);}
 void join(const Costs &y){for(int i=0;i<N;++i)w[i]=max(w[i],y.w[i]);}
};
struct Gridpt{
 double q,top,reach;
 Costs norms;
 double margin=1;
};
struct Checker{
 Env e;
 Pot pot;
 int verbosity=0;
 double cutoff=.05, failureQ=0, minmargin=1,loss=0,ratio=0;
 double nb=3, step=.005;
 I Kt,Kp,Kd,Yr,Yy;
 I v,d0,delta0;
 // For a whole step, [q0,q1] and [a0,a1].
 bool single(I q,I a,Costs&out,double &mrg){
   I z=cut(q+a,I(q.l,e.Q.h));
   if(z.empty())return true;
   q=cut(q,z-a);a=cut(a,z-q);
   if(a.empty()||q.empty())return true;
   Mass mu{e.boundh(z),boundU(e,z)};
   HCell c{{q,a,z,e.Q,e.C,e.h,e.d,e.k,e.boundR(q),e.P,0,0,0,0},e.P1};
   c.data(mu);
   auto l=c.local(4);
   auto m=pot.subtract(q,a,z,l);
   m.E-=convexity; // subtract a uniform lower bound on the w_i^2 terms
   if(m.E.l<=0||m.H.l<=0){failureQ=q.mid();return false;}
   I rr=1-sq(m.G)/(m.E*m.H);
   if(!m.good()||rr.l<cutoff){
     if(verbosity>1)printf("fail margin at q%.5f a%.6f det%.4f\n",q.mid(),a.mid(),rr.l);
     failureQ=q.mid();return false;
   }
   minmargin=min(minmargin,rr.l);mrg=min(mrg,rr.l);
   I zz=e.zeros(z);
   I dw=(1-z*zz)*l.dk+zz*(e.k-(c.R-a*(q+.5*a)*e.P)/z);
   I dv=(1-z*zz)*l.dl+zz*q*(c.R/(q*z)-a*e.P/(2*z));
   I p=expi(e.r-q-I(0,e.X.h));
   out.put(Costs::CR,m.norm2(l.rk,l.rl));
   out.put(Costs::CP,m.norm2(l.pk,l.pl));
   out.put(Costs::BR,m.norm2(l.Kr,l.Lr));
   out.put(Costs::BP,m.norm2(l.Kp,l.Lp));
   out.put(Costs::ZZ,m.norm2(inv(1-a),0));
   out.put(Costs::FY,m.norm2(dw,dv));
   // endpoint cross coefficients including Ch and Z terms.
   out.put(Costs::ER,m.norm2(Yr/(1-a)+p*d0*l.Kr,p*d0*l.Lr));
   out.put(Costs::EY,m.norm2(Yy/(1-a)+p*delta0*l.Kr+dw,p*delta0*l.Lr+dv));
   return true;
 }
 bool patch(I q,I a,Costs&out,double &mrg,int depth){
   if(single(q,a,out,mrg))return true;
   if(depth<=0)return false;
   if(q.width()>a.width()*.35){
      return patch(I(q.l,q.mid()),a,out,mrg,depth-1)&&patch(I(q.mid(),q.h),a,out,mrg,depth-1);
   }
   return patch(q,I(a.l,a.mid()),out,mrg,depth-1)&&patch(q,I(a.mid(),a.h),out,mrg,depth-1);
 }
 bool checkcorr(const Costs &cs){
   const auto &b=cs.w;
   I CR=b[Costs::CR],CP=b[Costs::CP],BR=b[Costs::BR],BP=b[Costs::BP],ZZ=b[Costs::ZZ],FY=b[Costs::FY];
   // |delta_j-P_j*delta_0^0| <= X, ||hatP||<=L
   I J=.5*(sq(e.Q)-sq(e.r));
   // coefficient of ||P|| in propagation <=1 for the current step
   I D=2*sq(1+e.xi)*e.B/(e.r*e.Q);
   I decay= -(2-e.am)+e.am*e.xi+2*sq(e.xi)*(1+e.xi)*(e.Q+.5*e.am);
   require(decay.h<0,"no decay");
   if((D*J).h>=1)return false;
   I ps=CP+D*(CR+e.C*ZZ),pp=ps/(1-D*J);
   I pd=D/(1-D*J),xs=J*pp+CR+e.C*ZZ,xd=J*pd;
   I U=1-2*(BR*xs+BP*pp),td=BR*xd+BP*pd;
   loss=1-U.l;if(U.l<=0)return false;
   I at=pos((e.A-.5*(sq(e.Q)-sq(e.r))/e.Q));
   I cr=I(b[Costs::ER])+td*d0.mag();
   I cy=I(b[Costs::EY])+td*delta0.mag()+at*pp;
   // endpoint Q(ρ,Y)
   Pair R{1,0},Y{0,1},V{v,1},DL{d0,delta0},D0{e.C*v,delta0};
   I M=1+e.Q-e.r*e.h,Ch=e.Ch;
   Square sqr0=sqr(Ch,V);
   sqr0+=sqr(-Ch/sq(1+e.r)+M*e.d/sq(e.r)-((1+e.r)*e.h-1-e.Q)*e.M0,R);
   sqr0+=sym(-2*M/e.r,R,D0);
   sqr0+=sqr(-e.Rm/sq(e.Q)+e.am*pot.val(e.Q),Y);
   sqr0+=sym(2*e.M0,Y,R);
   sqr0+=sym(2*e.Z0,Y,DL);
   // subtract 2|Y| at * pd * |delta0|
   sqr0.c -=2*at*pd*delta0.mag();sqr0.b+=pm((at*pd*d0.mag()).h);
   if(verbosity){
     printf("CR %.4f CP %.4f BR %.4f BP %.4f Z %.4f FY %.4f ER %.4f EY %.4f loss %.5f\n",CR.h,CP.h,BR.h,BP.h,ZZ.h,FY.h,b[6],b[7],loss);
     printf("Q0 ");show(sqr0.a);show(sqr0.b);show(sqr0.c);show(cr);show(cy);puts("");
   }
   sqr0.a-=convexity;sqr0.c-=convexity; // rho^2 and Y^2
   sqr0.a-=sq(cr)/U;sqr0.c-=sq(cy)/U;sqr0.b+=pm((cr*cy/U).h);
   if(sqr0.c.l>0&&sqr0.a.l>0)ratio=(sq(sqr0.b)/(sqr0.a*sqr0.c)).h;
   else ratio=1e6;
   return sqr0.good();
 }
 bool check(){
   d0=-e.C*e.r/(1+e.r)-e.r*e.M0;
   delta0=e.C-1;
   v=-e.r/(1+e.r);
   Yr=e.Ch*v-(1+e.Q-e.r*e.h)*e.C/e.r;
   Yy=e.Ch+e.C*e.Z0;
   double x=e.r.l;
   std::vector<Gridpt> grid;
   while(x<e.Q.h){
      double y=min(e.Q.h,x*(1+step));
      I q(x,y);
      I a=e.step(q);
      Gridpt node{x,y,(q+a).h,{},1};
      if(pot.val(q).h>0){failureQ=x;return false;}
      int na=max(1,int(std::ceil(nb*a.h/q.l/.035)));
      for(int i=0;i<na;++i){
       I b=cut(a,a.h*I(i,i+1)/na);
       if(!patch(q,b,node.norms,node.margin,5))return false;
      }
      grid.push_back(node);
      x=y;
   }
   // On a point x in a step, its origin is an earlier cell with reach >=x.
   // For each cost, upper envelope on the whole step. Then largest suffix mean.
   Costs bnd;
   std::array<I,Costs::N> acc{};
   for(int i=int(grid.size())-1;i>=0;--i){
     Costs e0=grid[i].norms;
     for(int j=i-1;j>=0&&up(grid[j].top+e.am.h)>=grid[i].q;--j)if(grid[j].reach>=grid[i].q)e0.join(grid[j].norms);
     double left=grid[i].q,right=grid[i].top;
     for(int l=0;l<Costs::N;++l){
       if(right>e.Q.l){bnd.put(l,e0.w[l]);}
       if(left<e.Q.l){
          acc[l]+=(I(min(right,e.Q.l))-left)*e0.w[l];
          bnd.put(l,acc[l]/(I(e.Q.l)-left));
       }
     }
   }
   for(auto &v:bnd.w)v=root(pos(e.B*v)).h;
   return checkcorr(bnd);
 }
};
}
