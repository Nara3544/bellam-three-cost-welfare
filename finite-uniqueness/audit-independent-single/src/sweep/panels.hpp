#pragma once
#include "density.hpp"
namespace sweep {
struct Panels {
 struct Data {
  I alpha,hh,b1,g1,c2,c3,squared;
  bool have=false;
  void grow(I u,I a,I b,I c,I d,I e,I f){
   if(have){
    alpha=hull(u,alpha);hh=hull(a,hh);b1=hull(b,b1);g1=hull(c,g1);
    c2=hull(d,c2);c3=hull(e,c3);squared=hull(f,squared);
   }else{alpha=u;hh=a;b1=b;g1=c;c2=d;c3=e;squared=f;have=true;}
  }
 };
 int n;
 const Density&d;
 Window const&z;
 I r,A,K,p,U,V,X,Q,last,cost;
 Panels(const Window&w,const Density&de):n(de.n),d(de),z(w),r(w.r),A(w.A),K(w.K),p(w.p),U(w.U),V(w.V),X(w.X),Q(r+A),last(Q-p*V),
   cost(join((1+I(r.l))*(expI(I(A.l)+I(p.l)*X.l)-1)-A.l,(1+I(r.h))*(expI(I(A.h)+I(p.h)*X.h)-1)-A.h)){}
 static I psi(double r0,double t0){return r0*(1-expI(I(-t0)))+I(t0)-1+expI(I(-t0));}
 bool sum(bool root,Coeff&out,I&x){
    I B=root?Q:last,b=root?Q+1:last;
    I dx=A/n,frac=root?I(1):1-p*V/A,alpha=p*V,beta=p*U/r;
    std::vector<Data> y(n);
    for(int j=0;j<n;j++){
       I s=I(j,j+1)/n,product=A*s,q=r+product;
       I w=d.width[j];
       if(!w.cut({U.l,V.h})||!w.low((V*q/last).l)||!w.high((U*q/r).h))continue;
       I a=p*w,Z=q+a,tail=A*(1-s)-a;
       if(!root)tail=tail-p*V;
       if(!tail.low(0)||!Z.high(B.h))continue;
       I end=s+a/A;
       int imax=min(n-1,int((end*n).h));
       I del=a/Z;
       if(!del.high((I(a.h)/(I(a.h)+q.l)).h))continue;
       if(del.h>=1)return false;
       I h=HH(Z,B,root),e=b-Z*h;
       if(!e.low(root?1:0))continue;
       I tau=pos(1-expI(-tail-p*X));
       I E=pos(tail+Z*(1-h));
       if(root){
          I H=hbound(Z,tail,B,p*X,alpha,beta,p*U);
          E=pos(tail-Z*H);
          E.high(pos(tail+Z*(1-h)).h);
       }else{
          E=I(0,(E+alpha*tail*.5).h);
       }
       E.high(tail.h);
       I hm=pos((tail-E)/Z+(root?0:1));
       I T(0,(tau*E/(1-del*tau)).h);
       if(hm.h>0)T.low((sq(E)/hm.h).l);
       if(root){
          I tw=second(Z,tail,Q,p*X,alpha,beta,h-1);
          T.cut(tw/I((1-del*tau).l,1));
       }
       // q*Z times the local mass error.
       I ww=I(.5)-a/6+I(0,sq(a).h)/24;
       I w1=I(1)/6-a/24+I(0,sq(a).h)/120;
       I t1=I(1)/6+del/12+sq(del)*I((I(1)/20).l,((I(1)/20)/(1-del)).h);
       I jb=t1/Z;
       I local=(root?1:0)-b*.5+b*a*jb+(1-del)*T+hull(q,Z)*(ww*e+w1*a*h);
       // On [q,Z], E_c decreases, as does h_c.
       I f=HH(q,B,root),Y=b-q*f;
       Y.low(root?1:0);
       I g=I(0,max(0.,(f-e).h))*.5;
       g.low(((h-Y)*.5).l);
       I prod=expI(-product-I(0,(p*X).h));
       I past=join(psi(r.l,product.l),psi(r.h,product.h))+I(0,(a*product).h);
       I e1=w*prod*local,b1=w*g,g1=w*past*local;
       I c2=w*(K*past+cost*prod)*local,c3=K*b1;
       I xar=w*(.5+a/3+sq(a)*I(.25,(I(.25)/(1-a)).h));
       for(int t=j;t<=imax;t++)y[t].grow(w,e1,b1,g1,c2,c3,xar);
    }
    I h0=0,g0=0,c0=0,s2=0;
    for(int i=0;i<n;i++){
       I len=cap(pos(frac*n-i),I(0,n));
       if(len.h==0)break;
       auto &u=y[i];
       if(!u.have)return false;
       I left=r+i*dx;
       I dist=I(min(1.,len.l),min(1.,len.h))*dx,J=dist/(left*(left+dist));
       h0=h0+u.hh*J;
       g0=g0+u.g1*J+u.b1*dist;
       c0=c0+u.c2*J+u.c3*dist;
       s2=s2+u.squared*dist;
    }
    out={h0,g0,c0};x=s2;
    return true;
 }
 bool apply(Window&b){
   if(Q.h>1||(A-p*V).l<=0)return true;
   Coeff first,second;I X0,X1;
   if(sum(true,first,X0)){
     if(!b.H.cut(first.h)||!b.G.cut(first.g)||!b.X.cut(X0))return false;
     if(sum(false,second,X1)){
        if(!b.B.cut(second.c))return false;
        return root2(b)&&b.possible(4);
     }
   }
   return true;
 }
};
}
