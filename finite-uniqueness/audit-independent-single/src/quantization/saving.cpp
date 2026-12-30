// Stress test of the quadratic coefficient in (J29). Floating point only.
// Build the Hessian in the original (r,a_i) coordinates as an operator.
// The proof of the limit instead uses equal-integral coordinates.
#include "../propose.hpp"
#include <cstdio>
#include <cstdlib>
namespace experiment {
struct Dual{
    double x,v;
    Dual(double a=0,double b=0):x(a),v(b){}
    friend Dual operator+(Dual a,Dual b){return {a.x+b.x,a.v+b.v};}
    friend Dual operator-(Dual a,Dual b){return {a.x-b.x,a.v-b.v};}
    friend Dual operator-(Dual a){return {-a.x,-a.v};}
    friend Dual operator*(Dual a,Dual b){return {a.x*b.x,a.v*b.x+a.x*b.v};}
    friend Dual operator/(Dual a,Dual b){return {a.x/b.x,(a.v-(a.x/b.x)*b.v)/b.x};}
};
void check(bool a){if(!a){std::fputs("failed floating diagnostic\n",stderr);std::abort();}}
double dot(const Guess&u,const Guess&v){return Trial::dot(u,v);}
Guess& add(Guess&u,double c,const Guess&v){return Trial::add(u,c,v);}
double norm(const Guess&u){
    double m=u.size()+1;
    double a=std::accumulate(u.begin(),u.end(),0.)/m;
    double n=a*a;
    for(double v:u)n+=(v-a)*(v-a);
    return std::sqrt(n);
}
struct Problem{
    int m,D;
    double K,G,order;
    Guess grad;
    Trial t;
    Polys<Dual> p;
    Problem(int n):m(n),D(std::max(8,int(std::ceil(46/std::log(1+.12*m))))),
       K(0),G(0),order(0),grad(n+1),t(n),p(n,D){
        t.solve();
        // G is affine coefficient extracted at two fixed values of K.
        Polys<double> z(m,D);z.z=t.z;z.prepare();z.forward(t.K);z.backward(t.K);
        G=z.G;K=t.K+z.T/G;z.forward(K);z.backward(K);
        Guess a=z.grad;
        check(norm(a)<1e-6);
        z.forward(K-1);z.backward(K-1);
        Guess dg=add(z.grad,-1.,a);
        auto&v=t.z;
        Guess q(v),u(m+1),dq(m+1),du(m+1);
        std::partial_sum(v.begin(),v.end(),q.begin());
        for(int i=m-2;i>=1;i--)u[i]=v[i+1]*(1-u[i+1]);
        int parity=!(m%2);
        double g=1/(1+v[0]);
        for(int i=1;i<=m-2;++i)g*=v[i];
        g*=parity?v[m-1]:1-v[m-1];
        double x=1-(1-v[1]+v[1]*u[1])/(1+v[0]),L=x-g;
        check(L>0);
        for(int i=0;i<=m;i++){
            grad[i]=-dg[i]/G+(z.C/(i?1-v[i]:1+v[0])-1)/z.d;
        }
        grad[m]+=1/v[m];dq[m-1]-=1/q[m-1];
        for(int i=1;i<=m-2;++i){
            double h=q[i]-v[i]*u[i];
            dq[i]-=1/h;
            du[i]=1/u[i]+v[i]/h;
            grad[i]+=1/v[i]+u[i]/h;
        }
        double c=1+g/L;
        grad[0]-=c/(1+v[0])+(1-x)/((1+v[0])*L);
        for(int i=1;i<=m-2;++i)grad[i]+=c/v[i];
        grad[m-1]+=c*(parity?1/v[m-1]:-1/(1-v[m-1]));
        grad[1]-=(1-u[1])/((1+v[0])*L);
        du[1]+=v[1]/((1+v[0])*L);
        for(int i=1;i<=m-2;++i){
            grad[i+1]+=du[i]*(1-u[i+1]);du[i+1]-=du[i]*v[i+1];
        }
        double w=0;
        for(int i=m;i>=0;--i){w+=dq[i];grad[i]+=w;}
        check(grad[0]<0);
        Guess dir(m+1);
        for(int i=0;i<=m;++i)dir[i]=std::sin(3.21*i+2)/(i?m:1.);
        auto f=[&](double t0){
           Guess y=v;add(y,t0,dir);
           z.z=y;z.prepare();z.forward(K);z.backward(K);
           Guess s(m+1);std::partial_sum(y.begin(),y.end(),s.begin());
           double h=0,logmass=std::log(y[m]/s[m-1]);
           for(int i=m-2;i>0;i--){
              h=y[i+1]*(1-h);
              logmass+=std::log(y[i]*h/(s[i]-y[i]*h));
           }
           double loggap=-std::log(1+y[0])+std::log(parity?y[m-1]:1-y[m-1]);
           for(int i=1;i<=m-2;++i)loggap+=std::log(y[i]);
           double left=1-(1-y[1]+y[1]*h)/(1+y[0])-std::exp(loggap);
           return logmass+loggap+std::log(z.d/(z.G*left));
        };
        double step=2.e-6;
        order=std::abs((f(step)-f(-step))/(2*step)-dot(dir,grad))/m;
        check(order<2.e-6);
    }
    Guess hess(const Guess&dir){
        for(int i=0;i<=m;i++)p.z[i]=Dual(t.z[i],dir[i]);
        p.prepare();p.forward(K);p.backward(K);
        Guess g(m+1);
        for(int i=0;i<=m;i++)g[i]=p.grad[i].v/G;
        return g;
    }
    void solve(){
        Guess b=grad,x(m+1),r=b,v=t.metric(r),d=v;
        double n=norm(b),a=dot(r,v);
        int it=0;
        for(;it<120 && norm(r)/n>3.e-10;++it){
            Guess w=hess(d);
            double y=dot(w,d);
            check(a>0&&y>0);
            add(x,a/y,d);add(r,-a/y,w);
            v=t.metric(r);double c=dot(v,r);d=add(v,c/a,d);a=c;
        }
        r=grad;add(r,-1,hess(x));
        double residual=norm(r)/n;
        double saving=(1+K)*(1+K)*dot(b,x)/(2.*m*m*m);
        check(residual<1.e-6&&saving>0);
        std::printf("m=%d D=%d it=%d grad-test=%.3g residual=%.3g saving=%.12g\n",
                     m,D,it,order,residual,saving);
        std::fflush(stdout);
    }
};
}
int main(int argc,char**argv){
    int last=argc>1?std::atoi(argv[1]):32768;
    for(int n=8;n<=last;n*=2)for(int m:{n-1,n})experiment::Problem(m).solve();
    std::puts("PASS floating diagnostics only, not interval bounds");
}
