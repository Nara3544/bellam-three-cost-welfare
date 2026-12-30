#pragma once
#include "path.hpp"
namespace sweep {
struct BoundPath: Ledger{
 Paths &graph;
 int length;

 using F=std::array<I,8>;
 BoundPath(Paths&g,int v=0):Ledger(g.c,v),graph(g),length(g.n){}
 bool check(double lambda,double kappa,double L,double k0,double margin=0){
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
   Causal flow(c);
   std::vector<F> v(length+1);
   for(int j=0;j<length;j++)for(auto&e:graph.v[j].arcs){
      int k=e.k;
      if(!graph.v[k].complete)continue;
      auto &s=e.led;
      I Z=graph.q(e.right);
      I d=c.A*e.left,t=c.A*e.right;
      I theta=-kappa*cube(t)-L*inv(1+k0*sq(t));
      I deriv=-kappa*(sq(d)+d*t+sq(t))+I(L)*k0*(d+t)/((1+k0*sq(t))*(1+k0*sq(d)));
      Square M=s.raw;
      M.e=M.e-margin-s.a*theta/sq(Z);M.g=M.g-margin-theta/Z;M.h=M.h-margin-deriv;
      double z=M.e.l>0&&M.h.l>0?(1-sq(M.g)/(I(M.e.l)*M.h.l)).l:-1000;
      det=min(det,z);
      if(!M.ok()){
        if(verbose){s.q.print("q");s.a.print("a");M.e.print("e");M.g.print("g");M.h.print("h");printf("fail det=%g\n",det);}
        return false;
      }
      I l=inv(1-s.a)-lambda*inv(s.w);Row W{l,l};
      Row R=tr*W+dr*s.B,E=(te-tg*tr)*W+(de-tg*dr)*s.B+s.Y;
      E.x=E.x-(bias+lip*t+curve*sq(t))/(s.w*Z);
      E.y=E.y-(lip+curve*(t+d))/s.w;
      auto D=flow.data(d,s.q,s.a,s.Xr.norm(M),s.Xd.norm(M));
      F val=v[j];
      for(int i=0;i<3;i++){
        I mx=D[3][i];
        for(int l=0;l<3;l++)mx=mx+D[l][i]*v[j][l].h;
        val[i]=val[i]+s.a*mx;
      }
      I a2=sq(s.a),x=expI(-d)*root(s.Vr.norm(M)),y=expI(-2*d)*root(s.Vd.norm(M));
      val[3]=val[3]+a2*W.norm(M);
      val[4]=val[4]+a2*s.B.norm(M);
      val[5]=val[5]+a2*R.norm(M)/ar;
      val[6]=val[6]+a2*E.norm(M)/sec;
      val[7]=val[7]+a2*(sq(x)*v[j][0].h+2*x*y*v[j][1].h+sq(y)*v[j][2].h);
      for(int i=0;i<8;i++)v[k][i].h=max(v[k][i].h,val[i].h);
   }
   auto s=v[length];
   I bulk=2*C*root(s[3]*s[4]),carry=root(2*s[7]),J=s[5]+s[6];
   score=(1-(J+bulk+carry)).l;
   if(verbose)printf("det=%.6g J=%.6g %.6g %.6g bulk=%.6g carry=%.6g score=%.6g\n",det,J.h,s[5].h,s[6].h,bulk.h,carry.h,score);
   return score>0;
 }
};
}
