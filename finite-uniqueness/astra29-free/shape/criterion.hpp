#pragma once
#include "collective.hpp"
namespace mesh {
using namespace cert;
#include "series.hpp"
constexpr int N=order+4;
struct PolyLR{
 I v[order+1][N][N]{};I eps=0,extra=0;
 I eval(I l,I r)const{
    I a=0;
    for(int k=order;k>=3;k--){
       I t=0;
       for(int i=k;i>=0;i--){
          I w=0;
          for(int j=k-i;j>=0;j--)w=w*r+v[k][i][j];
          t=t*l+w;
       }
       a=a*eps+t;
    }
    return a+extra;
 }
};
struct Test{
 Env e;
 I eps,q,z,M,V,h,R,Pi,ms,T,A,B;
 I mom[N],qp[N],ep[N],f[3];
 double tailsizes[3]{};
 I weight;
 void quadratic(I H){
    A=(f[0]+f[1])*(M-2*V-1)+q*R*(H-2*M+V)+f[2]*(V-M);
    B=sq(q)*weight+R*(1-M+2*V-q*ms);
 }
 bool prepare(I q0,int n,I E){
    q=q0;
    eps=E;
    require(eps.l>=0&&eps.h<=.03125&&q.h<=2./3,"series range");
    // X/eps is in [1/(1+eps),1], Y/eps=1, Z/eps in [1,1/(1-eps)].
    I wid=I(1)+I(inv(1+eps).l,1.);
    if(n==3) wid+=I(1,inv(1-eps).h);
    I length=q*eps*wid;
    z=cut(q+length,I(q.l,e.Q.h));
    if(z.empty())return false;
    // survival lies between 1-sum and exp(-sum)
    Pi=cut(I((1-length).l,1),expi(-length-I(0,e.X.h)));
    T=I(0,min(pos(e.Q-z).h,(1-expi(z-e.Q-e.X)).h));
    h=e.boundh(z);
    M=pos(e.Q-z*h);h=cut(h,(e.Q-M)/z);
    I H=pos(h-1);
    V=boundU(e,z);
    V.h=min(V.h,(T*M).h);
    if(H.l>0)V.l=max(V.l,(sq(M)/H).l);
    require(!V.empty(),"V");
    R=e.boundR(q);
    f[0]=R;f[1]=sq(q)*e.P*.5;f[2]=sq(q)*e.k;
    ms=pos(H-M);
    I sy=(1-Pi)*ms+Pi*pos(M-V);
    weight=e.Ch+Pi*(e.k*ms+sy*e.P);
    quadratic(H);
    mom[0]=H;mom[1]=M;mom[2]=V;
    I r=M.l>0?I((V/M).l,T.h):T;
    if(r.empty())r=T;
    for(int i=3;i<N;i++)mom[i]=mom[i-1]*r;
    qp[0]=ep[0]=1;
    for(int i=1;i<N;i++){qp[i]=qp[i-1]*q;ep[i]=ep[i-1]*eps;}
    return true;
 }
 template<int which, size_t count> PolyLR calc(const Term (&terms)[count]){
    PolyLR p;p.eps=eps;
    for(auto t:terms){
       I a=qp[t.q]*f[t.factor]*t.value;
       if(t.t>=0)a*=mom[t.t];
       p.v[t.degree][t.left][t.right]+=a;
    }
    if constexpr(which>=3)return p;
    I rem=0;
    for(int j=0;j<3;j++)rem+=f[j]*tails[which][j];
    I extra=rem*ep[order-2];
    // Cubic remainder in the terminal P for paths with a jump.
    int n=which==0?2:3;
    I c=inv(1-eps);
    I u=c*eps;
    I w=n*c*power(1+u,n-1);
    I dw=n*power(1+u,n-1)*(1+2*q*u+u*(2+2*q*u));
    I zmax=n*c;
    I drop=(1+eps)*power(q,3)*e.P1.mag()*(dw*power(zmax,3)/6+w*sq(zmax));
    if constexpr(which<3) tailsizes[which]=((extra+drop)*h).h;
    p.extra=pm(((extra+drop)*h).h);
    return p;
 }
 I zero(I l)const{
    I x=M-2*V-1, s=pos(M-V);
    I xx=cut(x+q*ms,e.Q-z-1-pos(z-q)*(h-1)-q*M-2*V);
    return (1-l)*R*xx+f[1]*x-(q*R+f[2])*s+l*sq(q)*weight;
 }
 std::array<I,3> difference(I L,I del){
    auto base=calc<3>(diff0),dd=calc<3>(diff1);
    I s2=pos(ms-(M-V)),s1=pos(M-V);
    I D=-q*R*(s1+q*s2)+q*f[1]*(3*s2-s1-2*(1+V))+f[2]*(1+M-q*(2*s2-s1));
    I tilde=base.eval(L,0)+pm(up(tailsizes[1]+tailsizes[2]));
    I nr3=mom[3];
    I db=(R+f[1])*(-3+5*M-14*V+6*nr3)+R*(q*(2*ms-3*(1+V))+3*sq(q)*ms)+f[2]*(1+V);
    I add=db-dd.eval(L,del);
    return {D,tilde,add};
 }
 bool check(I q0,I eps0){
    if(!prepare(q0,3,eps0))return true;
    if(B.l<=0)return false;
    auto g=calc<1>(terms1),d=calc<2>(terms2);
    I L(0,1),W(0,1);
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
    I D0=(L-q)*(2*L-q);
    I W1=(3-2*L)*A+D+tilde+den*D0/(1+2*eps*(L-q));
    I y0=L.mid();
    I W2=B*(4*sq(y0)-3*(1+q)*y0+sq(q)+(4*(L+y0)-3*(1+q))*(L-y0)) +D+tilde +
         eps*(-(3-2*L)*eqleft+(add-2*B*(L-q))*D0/(1+2*eps*(L-q)));
    I wt=cut(W1,W2);
    if(wt.empty())return true;
    // 2a-x/(1-x)-(1-a)b, divided by a^3.
    I curvature=-wt*(1+2*eps*(L-q))/(den*sq(q)*(1+eps*(L-q))*(1-eps*W));
    return curvature.l>.01 && curvature.h<128;
 }
};
}
