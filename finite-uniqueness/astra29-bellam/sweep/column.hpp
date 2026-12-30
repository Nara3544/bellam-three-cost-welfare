#pragma once
#include "second.hpp"
namespace sweep {
// Uniform upper and lower bounds on the prefix at gridpoints of a solution.
// The arrays store m*D and m*(R(0)-Rcont) for all possible left nodes.
struct Column {
 struct Sample{
   I R,D;
   bool used=false;
   void put(I r,I d){
     R=used?hull(R,r):r;D=used?hull(D,d):d;used=true;
   }
 };
 int n;
 Vec R,D;
 std::vector<Sample> next;
 Column(int n0):n(n0),R(n,I(-1e6,1e6)),D(n,I(0,1e6)),next(n){}
 void reset(){for(auto &s:next)s.used=false;}
 static I rate(I P){
  return P.l>=(I(2)/3).h?I(1):I(4)/(27*sq(I(P.l))*(1-I(P.l)));
 }
 void local(int i,int top,I q,I Z,I w,I pos0,I p,I r,I A,I K,I x,I cost,bool disc,I&rv,I&dv){
    I a=p*w,ep=expI(-pos0);
    auto aux=[](double a){return I(a)-1+expI(I(-a));};
    I rc=cost*ep+K*(r*(1-ep)+join(aux(pos0.l),aux(pos0.h)));
    I d=I(0,(2*K*rate(expI(-A-x))*w*logI(1+pos0/r)).h);
    // Use the common cap for the entire preceding prefix in this line.
    I er=I(-(d*pos0*(q+r)*.5).h,(K*pos0*w).h);
    d.cut(D[i]);er.cut(R[i]);
    rv=rc+p*er;dv=p*d;
    rv.cut(I(0,(K*q).h));
    I c0=cost+K*(1-r);
    I f=K-c0*ep*(.5-a/6+I(0,sq(a).h)/24);
    I g=w*f-(1-a)*(q+a*.5)*d;
    I Y=pos(A-pos0-a),discount=expI(-Y-x);
    I div=join(q/Z,rate(discount));
    I val=rv-I(0,(dv*a*(q+a*.5)).h);
    I source=2*w*pos(val)*div;
    I e=pos0+a;
    I rd=expI(e-I(0,x.h))*g;
    I dd=source*join(expI(2*e-2*x),disc?expI(2*e):expI(2*A));
    for(int j=i;j<=top;j++)next[j].put(rd,dd);
 }
 bool finish(I r,I A){
    I dx=A/n,u=0,g=0;
    for(int j=0;j<n;j++){
       Sample &s=next[j];if(!s.used)return false;
       I y=r+j*dx,v=s.D*dx/(y*(y+dx));
       I e=I(j,j+1)*dx;
       // Empty intersections can indicate a strip with no actual nodes.
       R[j].cut(expI(-e)*(g+I(0,1)*dx*s.R));
       D[j].cut(expI(-2*e)*(u+I(0,1)*v));
       u=u+v;g=g+dx*s.R;
    }
    return true;
 }
};
}
