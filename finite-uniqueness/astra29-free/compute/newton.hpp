#pragma once
// Heuristic high-precision centers only. The certificate uses a separate
// integer implementation and does not trust CG, Newton, or the arithmetic here.
#include "shape_witness.hpp"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <numeric>
namespace lift {
using namespace std;
using Vec=vector<double>;
struct Dual{
 double v,d;
 Dual(double x=0,double y=0):v(x),d(y){}
};
inline Dual operator-(Dual x){return {-x.v,-x.d};}
inline Dual operator+(Dual x,Dual y){return {x.v+y.v,x.d+y.d};}
inline Dual operator-(Dual x,Dual y){return {x.v-y.v,x.d-y.d};}
inline Dual operator*(Dual x,Dual y){return {x.v*y.v,x.v*y.d+x.d*y.v};}
inline Dual operator/(Dual x,Dual y){double a=x.v/y.v;return {a,(x.d-a*y.d)/y.v};}
inline double scalar(double x){return x;}
inline double scalar(Dual x){return x.v;}
struct DD{
 double v,l;
 DD(double x=0,double y=0):v(x),l(y){}
};
inline double scalar(DD x){return x.v+x.l;}
inline DD renorm(double a,double b){
 double h=a+b;return {h,b-(h-a)};
}
inline DD operator-(DD x){return {-x.v,-x.l};}
inline DD operator+(DD x,DD y){
 double h=x.v+y.v;double u=h-x.v;
 return renorm(h,((x.v-(h-u))+(y.v-u))+(x.l+y.l));
}
inline DD operator-(DD x,DD y){return x+(-y);}
inline DD operator*(DD x,DD y){
 double p=x.v*y.v;
 return renorm(p,fma(x.v,y.v,-p)+(x.v*y.l+x.l*y.v));
}
inline DD operator*(DD x,double y){
 double p=x.v*y;
 return renorm(p,fma(x.v,y,-p)+x.l*y);
}
inline DD operator*(double x,DD y){return y*x;}
inline DD operator/(DD x,DD y){
 double a=x.v/y.v;
 DD r=x-y*a;
 return renorm(a,(r.v+r.l)/y.v);
}
template<class R> struct Grad {
 int m,N;
 struct Row{
   R J[60],P[60],H[60],V[60];
 };
 vector<R> q;
 vector<Row> data;
 double bin[60][60]{};
 explicit Grad(int m,int N):m(m),N(N),q(m+1),data(m+1){
   cert::require(2<=N && N<=58,"moment order");
   for(int i=0;i<=N;i++){
     bin[i][0]=1;
     for(int j=1;j<=i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];
   }
 }
 // x[0]=r, x[1..m]=increments. When fix is positive take the
 // gradient with K fixed at that value. Otherwise choose K at this x.
 R run(const vector<R>&x,vector<R>&g,double fix=0){
   g.resize(m+1);
   q[0]=x[0];
   R C=1+x[0],G=0;
   for(int i=0;i<m;i++){q[i+1]=q[i]+x[i+1];C=C/(1-x[i+1]);}
   R S=1+q[m],d=C-S;
   R ax[60],bx[60],vx[60];
   for(int j=0;j<=N;j++)data[m].V[j]=0;
   for(int i=m-1;i>=0;--i){
     R a=x[i+1],u=a/q[i+1];
     auto &v=data[i+1].V;
     auto &[J,P,H,V]=data[i];
     G=G+a*(1+v[1]);
     J[N]=0;
     for(int j=N-1;j>=0;--j)J[j]=v[j+1]+u*J[j+1];
     ax[0]=bx[0]=1;vx[0]=v[0];
     for(int j=1;j<=N;j++){
       ax[j]=ax[j-1]*a;bx[j]=bx[j-1]*(1-a);vx[j]=v[j]*bx[j];
     }
     for(int n=0;n<=N;n++){
       R p=0,h=0;
       for(int j=0;j<=n;j++){
         p=p+ax[n-j]*vx[j]*bin[n][j];
         h=h+J[j]*((j&1)?-bin[n][j]:bin[n][j]);
       }
       P[n]=p;H[n]=h;
       V[n]=p+u*ax[n]*h;
     }
     V[0]=V[0]+a/q[i];
   }
   R h=1+data[0].V[0],K=fix>0?R(fix):(S+d*h)/G;
   R lam[60]{},nx[60],adj[60];
   vector<R> dq(m);
   lam[0]=d;
   for(int i=0;i<m;i++){
     R a=x[i+1],u=a/q[i+1],du=0;
     auto &[J,P,H,V]=data[i];
     ax[0]=bx[0]=1;
     for(int j=1;j<=N;j++){ax[j]=ax[j-1]*a;bx[j]=bx[j-1]*(1-a);}
     for(int j=0;j<=N;j++)nx[j]=adj[j]=0;
     R p=lam[0]/q[i],c=-p*a/q[i];
     for(int n=0;n<=N;n++){
       R w=lam[n],t=w*ax[n];
       if(n)p=p+w*n*((P[n-1]-P[n])/(1-a)+u*ax[n-1]*H[n]);
       du=du+t*H[n];
       for(int j=0;j<=n;j++){
         nx[j]=nx[j]+w*ax[n-j]*bin[n][j];
         adj[j]=adj[j]+t*((j&1)?-bin[n][j]:bin[n][j]);
       }
     }
     for(int j=0;j<=N;j++){adj[j]=adj[j]*u;nx[j]=nx[j]*bx[j];}
     for(int j=0;j<N;j++){
        nx[j+1]=nx[j+1]+adj[j];
        du=du+adj[j]*J[j+1];
        adj[j+1]=adj[j+1]+u*adj[j];
     }
     nx[1]=nx[1]-K*a;
     for(int j=0;j<=N;j++)lam[j]=nx[j];
     dq[i]=c-du*u/q[i+1];
     g[i+1]=1-h+C*h/(1-a)+p+du*(1-u)/q[i+1]-K*(1+data[i+1].V[1]);
   }
   R sum=0;
   for(int i=m-1;i>=0;--i){g[i+1]=g[i+1]+sum;sum=sum+dq[i];}
   g[0]=1-h+C*h/(1+x[0])+sum;
   return K;
 }
};
inline double dotprod(const Vec&a,const Vec&b){
 return inner_product(a.begin(),a.end(),b.begin(),0.);
}
inline double maxabs(const Vec&x){
 double top=0;
 for(double v:x){cert::require(isfinite(v),"nonfinite trial");top=max(top,abs(v));}
 return top;
}
inline Vec initial(int m){
 auto [r,a]=cert::seed(m);a.insert(a.begin(),r);return a;
}
struct Prec {
  int m;
  double A,B,C,det,total;
  Vec diag;
  Prec(const Vec& x,double k):m(int(x.size())-1),diag(m+1){
    double r=x[0],Q=accumulate(x.begin(),x.end(),0.),S=1+Q;
    double ea=exp(Q-r),c=(1+r)*ea,d=c-S;
    Vec H(m+1);
    H[m]=1;
    double q=Q;
    for(int i=m;i>0;--i){
       double a=x[i],p=q-a;
       H[i-1]=exp(-a)*H[i]+S*a*(1./p+4*exp(-a*.5)/(p+a*.5)+exp(-a)/q)/6;
       q=p;
    }
    double h=H[0],g=S-r*h,z=(h+1./(Q*ea))/S;
    A=(2*ea+d/(r*r))*g+(k-d/r)*(g-h)-(1-r)*ea*h;
    B=-(c-1)*g/r+(k-d/r)*(1-r*z)-r*ea*(h+z);
    C=c*h+2*(c-1)*z-d/(ea*Q*Q)-k*(1/Q-1/(Q*Q)+(1-r)/(ea*Q*Q));
    det=A*C-B*B;
    if(det<10||A<0||C<0){A=70;B=-12;C=10;det=A*C-B*B;}
    q=r;total=0;
    for(int i=1;i<=m;i++){
       double u=H[i-1],v=S-q*u;
       double st=k*(q-1)+(d+k*(1-r))*exp(r-q);
       diag[i]=1./(c*h-k*(v-u)+st*(1-Q+q*v)/(q*q));
       total+=diag[i];q+=x[i];
    }
  }
  Vec apply(const Vec&g)const{
     Vec u(m+1);
     double mean=dotprod(diag,g)/total;
     double gr=g[0]-mean;
     double dr=(C*gr-B*mean)/det,dQ=(A*mean-B*gr)/det;
     u[0]=dr;
     for(int i=1;i<=m;i++)u[i]=diag[i]*(g[i]-mean+(dQ-dr)/total);
     return u;
  }
};

inline int order(int m){
 return m<14?46:m<22?38:m<40?31:m<70?25:m<125?21:m<250?18:m<450?15:m<800?14:m<1600?12:m<2600?11:10;
}
inline int hess_order(int m){return m<15?10:m<33?8:m<90?6:m<210?5:m<600?4:3;}
struct Step {
    int m;
    Grad<Dual> hv;
    vector<Dual> xc,gc;
    Vec yp;
    bool verbose=false;
    int nsteps=0;
    explicit Step(int m):m(m),hv(m,hess_order(m)),xc(m+1),yp(m+1){}
    Vec lin(const Vec&x,const Vec&g,double k,double tol){
       Prec prec(x,k);
       for(int i=0;i<=m;i++)xc[i].v=x[i];
       Vec out(m+1),r=g,z=prec.apply(r),p=z;
       double old=dotprod(z,r),start=old;
       int loops=0;
       for(;loops<40 && old>start*tol*tol;loops++){
          for(int i=0;i<=m;i++)xc[i].d=p[i];
          hv.run(xc,gc,k);
          for(int i=0;i<=m;i++)yp[i]=gc[i].d;
          double a=old/dotprod(yp,p);
          cert::require(isfinite(a) && a>0,"CG positivity");
          for(int i=0;i<=m;i++){
              out[i]+=a*p[i];
              r[i]-=a*yp[i];
          }
          z=prec.apply(r);
          double nd=dotprod(z,r);
          for(int i=0;i<=m;i++)p[i]=z[i]+(nd/old)*p[i];
          old=nd;
       }
       if(verbose)cerr<<" g "<<maxabs(g)<<" steps "<<loops<<" residual "<<sqrt(old)<<" move "<<maxabs(out)<<endl;
       nsteps+=loops;
       return out;
    }
    template<class R> void advance(vector<R>&x,Grad<R>&calc,double tol){
        vector<R> g;
        double k=scalar(calc.run(x,g));
        Vec xd(m+1),gd(m+1);
        for(int i=0;i<=m;i++){xd[i]=scalar(x[i]);gd[i]=scalar(g[i]);}
        auto dx=lin(xd,gd,k,tol);
        for(int i=0;i<=m;i++)x[i]=x[i]-dx[i];
    }
    vector<DD> solve(int stages=2){
        Vec x=initial(m);
        Grad<double> first(m,min(20,order(m)));
        for(int j=0;j<(m<90?4:3);++j)advance(x,first,j?1e-6:1e-4);
        vector<DD> y(x.begin(),x.end());
        Grad<DD> polish(m,order(m));
        for(int j=0;j<stages;++j)advance(y,polish,1e-10);
        if(verbose){
            vector<DD> grad;
            DD k=polish.run(y,grad);
            Vec g;
            for(auto t:grad)g.push_back(scalar(t));
            cerr<<setprecision(16)<<"m "<<m<<" final max grad "<<maxabs(g)<<" total CG "<<nsteps<<" trial K "<<k.v<<endl;
        }
        return y;
    }
};
} // namespace lift
