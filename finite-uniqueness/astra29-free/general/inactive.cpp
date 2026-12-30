// Exclude a positive cost with zero score at the high value.
// The independent variables are t, eta, R, x, w=1/W, and K.
#include "low.hpp"
#include <chrono>

using namespace low;
namespace {
bool ge(I &x,I y){x.l=max(x.l,y.l);return !x.empty();}
bool le(I &x,I y){x.h=min(x.h,y.h);return !x.empty();}
struct Box {
  I t{.225,1.72},eta{0,.52},R{.005,1.05},x{0,1.05},w{.002,5},K{1.7,4.544};
  I& at(int j){
    switch(j){
      case 0:return t;case 1:return eta;case 2:return R;
      case 3:return x;case 4:return w;case 5:return K;
    }
    throw std::logic_error("axis");
  }
  void print(){
    for(int i=0;i<6;i++)show(at(i));
    puts("");fflush(stdout);
  }
};
I integral(double R,double a){
  I r=R,p=a;
  return (sq(p)-2*r*p+2*sq(r)*logi(1+p/r))/4;
}
I logmass(I a,I r,int N){
  I L=logi(1+a/r);
  return N?(L+sq(L)/(2*N)+sq(L)*L/(6*N*N)):L;
}
struct Check {
  Regime mode;
  long count[32]{};
  long cells=0;
  int fail(int j){++count[j];return j;}
  // Required lower bound on the last live profit, evaluated at a
  // trial fraction of the live flow. Any passing fraction is usable.
  I profit(I R,I x,I w,I a,I eta,I A,I K,I D,I beta,I y,double tail){
    double left=0,right=1;
    I lam=sq(K)*x/D*maxval(I(.25),beta.h<=3?I(0):I(tail)/3);
    for(int j=0;j<7;j++){
      double u=.5*(left+right);
      I t=a*u,P=expi(-t);
      I den=R+t;
      I cost=maxval(D*maxval(1+P/den,P/(1-P)),lam*P*(1+(R+x)/(1-P)));
      I neg=pos(cost-K*R)/den;
      I rho=A*(1-u*(1-eta))/(1+den);
      if((w*(rho+(1+rho)*neg)).h<1){
        y=maxval(y,(1-u)*(1-eta)/(1-u*(1-eta)));
        right=u;
      } else left=u;
    }
    return y;
  }
  int run(Box &b,int rounds){
    ++cells;
    auto &[t,eta,R,x,w,K]=b;
    int N=mode.N;
    Growth g(t,N);
    I C=g.C,A=g.A;
    if(!le(K,mode.cap)||!ge(K,C-1))return fail(1);
    if(!le(R,(K+1)*A*(1-eta)/C-1-x))return fail(2);
    if(!le(eta,1-C*(1+R+x)/((K+1)*A)))return fail(3);
    I a=A*(1-eta),h=g.gap+eta*A, B=C*(1+R);
    I delta=h+(C-1)*R,D=delta+C*x;
    I X(0,1e4),beta(1,7.36),nu(1,1e5),y(0,1);
    for(int it=0;it<rounds;it++){
      if((K-(C-1)).h<=0||!ge(R,(h+C*x)/I((K-(C-1)).h)))return fail(4);
      if(!le(x,((K-C+1)*R-h)/C)||!ge(K,C-1+(h+C*x)/R))return fail(5);
      if(!narrow(D,delta+C*x)||!narrow(B,C*(1+R))||!narrow(delta,h+(C-1)*R))return fail(6);
      if(!le(D,K*R)||!le(K,mode.cap)||!ge(K,D/R))return fail(7);
      if(!ge(a,(B+C*x)/(K+1))||!ge(K,(B+C*x)/a-1))return fail(8);
      if(!le(x,((K+1)*a-B)/C)||!le(R,((K+1)*a-C)/C-x))return fail(9);
      if(!ge(w,R/a)||!le(R,w*a))return fail(10);
      if(!le(w,inv(logmass(a,R+eta,N))))return fail(11);
      if(!ge(y,(B+C*x)*(1+w)/(1+(1+K)*w))||!le(w,inv(logmass(a,1+R-y,N))))return fail(12);
      if(!narrow(a,A*(1-eta))||!narrow(eta,1-a/A)||!narrow(h,g.gap+eta*A))return fail(13);
      // J/W-C*x*(1+w); all the J terms here are in units 1-s.
      if(!narrow(beta,(R+x)*K/D)||!narrow(nu,(x+w*a)*K/D))return fail(14);
      // Monotonic upper end of beta and affine tangents for nu.
      auto bend=[&](double x0){
        return (K.h*(I(R.h)+x0))/(I(h.l)+(I(C.l)-1)*R.h+I(C.l)*x0);
      };
      if(!le(beta,maxval(bend(x.l),bend(x.h))))return fail(14);
      I R0=R.l,F=1-I(eta.l),U=g.Aleft*F;
      I Up=F*(N?1-g.Aleft/N:I(1));
      auto bound=[&](double x0,I shift){
        I den=I(C.l)*(1+R0+x0)*(1+shift)-(1+R0);
        I sum=U+Up*shift;
        return K.h*(I(x0)+w.h*sum)/(den-sum);
      };
      I len=I(t.h)-t.l;
      I n0=maxval(bound(x.l,0),bound(x.h,0));
      I n1=maxval(bound(x.l,len),bound(x.h,len));
      if(!le(nu,maxval(n0,n1)))return fail(14);
      if(!le(beta,nu)||!ge(nu,beta))return fail(15);
      Dual db{nu.h,beta.h,max(0.,(x/(2*R)).l)};
      if(beta.h>3 && beta.h<=6){
        I M=(K*I(x.h)/(delta+C*x.h)).h;
        if(M.h<3){
          I b=beta.h;
          db.tail=min(1.,(1-(1-M*(b-3)*(b+1)/(4*(b-M)))/b).h);
        }
      }
      I q=db.peak(),incl=K*q-C*(1+w);
      if(incl.h<0||!le(X,x*incl))return fail(16);
      if(!ge(K,C*(1+w)/q.h))return fail(17);
      if(!le(w,K*q/C-1))return fail(18);
      if(!le(X,D*db.excess(0)-C*x*(1+w)))return fail(19);
      double price=db.choose((K*x/D).mid());
      I rest=db.excess(price);
      I rate=C*(1+w)-K*price;
      if(!le(X,delta*rest+x*(K*price-C*(1+w-rest))))return fail(20);
      if(!le(X,D*rest-x*rate))return fail(20);
      if(rate.l>0&&!le(x,D*rest/rate))return fail(20);
      // Required gap B-S_0 from the live gain estimate.
      I I0=integral(R.l,a.h);
      I G=N?I0*(N-1)/N+a*eta*(N+1)/(2*N):I0+a*eta*.5;
      G=minval(G,a*pos(a-R/w));
      I margin=K*(a+G)-B;

      // Algebraically combine the two t terms.  Anchor at the smaller
      // t and use the first derivatives on the entire interval.
      I p0=I(C.l)*(1+R0);
      I d0=(I(C.l)-1)*(1+R0)-U;
      I der=(1+w)*(1+R0)*C-(1+w*K.h)*F*(N?1-A/N:I(1));
      I req=d0+w*(p0-K.h*(U+G.h))+der*(t-t.l);
      if(!ge(X,req))return fail(21);
      if(!ge(X,delta-w*margin))return fail(21);
      if(margin.l>0&&!ge(w,(delta-X)/margin))return fail(21);
      if(!ge(K,(B+(delta-X)/w)/(a+G)))return fail(22);
      if(!le(delta,X+w*(K*(a+G)-B)))return fail(22);
      // Insert at the front.  A non-positive lower bound is harmless.
      I e=pos(w*a-R);
      for(double c:{.05,.10,.15,.20,.25,.30,.35,.4,.50}){
        I u=R*c;
        if(u.h>=1)continue;
        I diff=R*u/(1-u);
        I ratio=1-I(c);
        I score=R*(K-(C-1)/ratio)-(h+C*diff)/ratio;
        I gain=c*(w+e)*score-C*diff*(1+w);
        if(!ge(X,gain))return fail(23);
      }
      if(it+1<rounds)continue;
      y=profit(R,x,w,a,eta,A,K,D,beta,y,db.tail);
      if(!le(y,1))return fail(24);
      // Insert at the very top, giving it a fixed certified profit.
      I Y=y.l,q0=Y/C;
      I T=1+R+a-Y;
      for(double trial:{.025,.05,.075,.1,.13,.16,.20,.0125}){
        I j=trial;
        I change=B*j/(1-j);
        I drift=change-Y*j;
        I L=pos((1-q0)*(B-(X+drift)/w)-(1+K)*q0*h);
        I n=K+(L-delta-drift)/T;
        I gain=Y*j*(1+w*n)-(1+w)*change;
        if(!ge(X,gain))return fail(25);
      }
    }
    return 0;
  }
  long leaves=0;
  int depth=0;
  long budget=0;
  bool search(Box b,int d=0){
    depth=max(d,depth);
    if(budget && cells>=budget)return false;
    int action=run(b,d>=15?2:1);
    if(action){++leaves;return true;}
    double wide=0;
    int axis=-1;
    const double cost[]={2.,4.,4.,8.,1.1,.13};
    for(int i=0;i<6;i++){
      double a=cost[i]*b.at(i).width();
      if(a>wide){wide=a;axis=i;}
    }
    if(wide<1e-11||d>140||axis<0){
      puts("UNRESOLVED");b.print();return false;
    }
    double c=b.at(axis).mid();
    auto rhs=b;
    b.at(axis).h=c;rhs.at(axis).l=c;
    return search(b,d+1)&&search(rhs,d+1);
  }
};
}
int main(int argc,char**argv){
  using Clock=std::chrono::steady_clock;
  int idx=argc>1?std::atoi(argv[1]):0;
  require(idx>=0&&idx<=3,"regime");
  Check check{regimes[idx]};
  if(argc>2)check.budget=std::atol(argv[2]);
  auto begin=Clock::now();
  Box b;
  bool complete=check.search(b);
  for(int i=1;i<=25;i++)if(check.count[i])std::printf("%d %ld\n",i,check.count[i]);
  std::printf("mode %d nodes %ld depth %d leaves %ld secs %.3f %s\n",idx,check.cells,check.depth,check.leaves,
      std::chrono::duration<double>(Clock::now()-begin).count(),complete?"PASS":"FAIL");
  return !complete;
}

