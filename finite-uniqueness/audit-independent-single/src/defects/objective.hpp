// A scalar objective and Hessian independent of the moving-node variation.
// z[0]=r, z[1]=Q and z[i+1]=a_i. Use only epsilon=rho+sum w_i for the result.
#pragma once
#include "tape.hpp"
namespace defect_ad {
struct Direct:Tape{
 int n,D=0,bins;
 I theta=0,extra=0;
 std::vector<int> q;
 int c0,c1;
 int plus(int x,int y){return linear(x,y);}
 int minus(int x,int y){return linear(x,y,1,-1);}
 int invx(int x){I v=inv(value(x));return unary(x,v,-sq(v),2*cube(v));}
 int chi(int x){I a=value(x);return unary(x,excess(a),a/(1-a),inv(sq(1-a)));}
 int powx(int x,int j){
  if(j==0)return c1;
  if(j==1)return x;
  I t=value(x);
  return unary(x,powi(t,j),j*powi(t,j-1),(j*(j-1))*powi(t,j-2));
 }
 int cont(int x){return integral(x,c0,1,Hc(J::coordinate(value(x),0),J::coordinate(value(1),2)));}
 Direct(I r,I A,I K,const Vec&a,const Vec&points,int bins_):n(a.size()),bins(bins_),q(n+1){
  input(r);input(r+A);
  I u=0x1p-10;
  need(n>=2&&int(points.size())==n+1&&r.l>=.0625&&(r*10).h<1&&A.l>.48&&A.h<.6&&(r+A).h<.71&&K.l>=4&&K.h<4.56,"direct domain");
  I P=1;
  for(int i=0;i<n;i++){
   input(a[i]);
   need(a[i].l>0&&(10*a[i]).h<=1,"width");
   P=P*(1-a[i]);
   theta.h=max(theta.h,((a[i]+u)/(2*(points[i+1]-2*u))).h);
  }
  need(P.l>.52&&theta.h<.25,"nonroot Cauchy disk");
  D=3;while(D<=64&&powi(theta,D).h>0x1p-65)D++;
  need(D<=64,"degree");
  c0=input(0);c1=input(1);
  int k=input(K),R=0,Q=1,B=minus(Q,R),s=c0;
  value(B)=cap(value(B),A);
  std::vector<int> left(n+1),right(n+1);left[0]=R;right[n]=Q;
  for(int i=1;i<=n;i++){
   left[i]=plus(left[i-1],i+1);
   right[n-i]=minus(right[n-i+1],n-i+2);
   s=plus(s,chi(i+1));
  }
  q[0]=R;q[n]=Q;
  for(int i=1;i<n;i++){
   I b=double(i)/n;
   q[i]=linear(left[i],right[i],1-b,b);
   value(q[i])=cap(value(q[i]),points[i]);
  }
  I scale=expI(A+value(s)),C=(1+r)*scale;
  J primary(C-1-value(Q));
  primary.g[0]=-r*scale; primary.g[1]=C;primary.g[2]=C-1;
  primary.h[0][0]=(r-1)*scale;
  primary.h[1][0]=primary.h[2][0]=primary.g[0];
  primary.h[1][1]=primary.h[2][1]=primary.h[2][2]=C;
  int d=integral(R,s,Q,primary);
  value(d)=cap(value(d),I(((1+I(r.l))*(expI(A.l+I(value(s).l))-1)-A.l).l,((1+I(r.h))*(expI(A.h+I(value(s).h))-1)-A.h).h));
  int X=c0,dG=c0;
  std::vector<int>M(D+1,c0),W(D+1),v(D+1);
  for(int i=n;i>=1;--i){
   int t=q[i-1],Z=q[i],a0=i+1,iz=invx(Z),delta=times(a0,iz);
   auto vals=integrate(value(t),value(a0),value(Q),value(Z),bins);
   int e=integral(t,a0,Q,vals.e),z=integral(t,a0,Q,vals.z);
   W[D]=c0;
   for(int j=D-1;j>=0;j--)W[j]=times(delta,plus(M[j+1],W[j+1]));
   int a2=powx(a0,2),ma=minus(c0,a0),ca=minus(c1,a0);
   dG=plus(dG,plus(times(times(a0,Z),X),times(a2,z)));
   X=plus(times(ca,X),times(a2,plus(e,times(powx(iz,2),plus(M[2],W[2])))));
   if(i==1)break;
   for(int j=0;j<=D;j++){
    v[j]=plus(times(powx(ca,j),M[j]),times(powx(ma,j),W[j]));
   }
   for(int j=0;j<D;j++)for(int l=D;l>j;l--)v[l]=plus(v[l],times(a0,v[l-1]));
   M.swap(v);
   M[0]=plus(cont(t),X);
   M[1]=minus(minus(Q,t),times(t,M[0]));
  }
  int H0=cont(R);
  J hc0=Hc(J::coordinate(r,0),J::coordinate(value(Q),2));
  I L=logI(1+A/r),Y=value(Q);
  J gain((r-1)*hc0.v+(1+Y)*L-A);
  gain.g[0]=r*(hc0.v+1)-1-Y;gain.g[2]=(r-1)*hc0.g[2]+L+inv(Y);
  gain.h[0][0]=hc0.v+1+gain.g[0];
  gain.h[2][0]=r*hc0.g[2]-1;gain.h[2][2]=(r-1)*hc0.h[2][2]+(Y-1)/sq(Y);
  int Gc=integral(R,c0,Q,gain);
  int h=plus(plus(c1,H0),X);
  minus(plus(plus(c1,Q),times(d,h)),times(k,minus(Gc,dG)));
  extra=ball(0x1p-30);
 }
 Matrix test(){
  auto m=hessian(n+2);
  for(int i=0;i<n+2;i++)for(int j=0;j<n+2;j++)if(i!=1&&j!=1)m[i][j]=m[i][j]+extra;
  return m;
 }
};
}
