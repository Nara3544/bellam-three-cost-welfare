#include "core.hpp"
namespace fine {
void one(int n,I r,I L,I K,I target,double proposal){
 Datum data(r,L,K);
 need(data.d.h<(I(109)/25*r).l,"activation slack");
 need(r.l>.17&&r.h<.20&&L.l>.86&&L.h<.91,"interior");
 std::vector<I> x(n),y(n);
 I a,b,H=L/n;
 for(int i=0;i<n;i++){
  auto p=pair(data,r+i*H);
  x[i]=p[0].h;y[i]=p[1].h;
  if(!i)a=p[0].hp,b=p[1].hp;
 }
 auto m=[&](int i){return x[i].mid()-(1-proposal)*y[i].mid();};
 std::vector<double> v(n+1);
 v[0]=1;
 if(n>=2)v[1]=(2*m(0)-H.mid()*(a.mid()-(1-proposal)*b.mid()))/(m(0)+m(1));
 for(int i=1;i<n-1;i++)v[i+1]=(4*m(i)*v[i]-(m(i)+m(i-1))*v[i-1])/(m(i)+m(i+1));
 v[n]=0;
 auto eval=[&](Vec &u,I e){
  I out=u[0]*(1-I(v[1]))/H-e*.5;
  for(int i=1;i<n;i++)out=out+u[i]*v[i]*(2*I(v[i])-v[i+1]-v[i-1])/H;
  return out;
 };
 I full=eval(x,a),major=eval(y,b);
 need(major.l>0&&full.l>0,"positive energies");
 I rat=1-full/major;
 printf("n=%d ",n);r.print("r");L.print("L");K.print("K");full.print("T");major.print("That");rat.print("ratio");puts("");
 need(rat.l>target.h,"residual lower bound");
}
void run(){
 for(int n:{1,8,32,128,512,2048}){
  I k=I(403)/100;
  one(n,I(193318)/1000000,I(90056604)/100000000,k,
   n==2048?I(8774244)/100000000:n==512?I(87742)/1000000:(n==1? I(85)/1000:I(87)/1000),.08774247);
  one(n,I(173187)/1000000,I(86888228)/100000000,I(109)/25,
   n==2048?I(8154520)/100000000:n==512?I(81545)/1000000:(n==1?I(79)/1000:I(81)/1000),.08154523);
 }
 puts("PASS limiting relative Hessian witnesses at both odds");
}
}
int main(){envcheck();fine::run();}
