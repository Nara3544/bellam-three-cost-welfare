// Test harness only. Receive single rational evaluations rounded to binary64.
// One ulp on each side covers the exact inputs serialized by test.py.
#include "criterion.hpp"
using namespace mesh;
I get(){
    double x;
    require(std::scanf("%la",&x)==1,"missing test data");
    return pad(x);
}
void pairout(I x){
    require(!x.empty(),"empty test interval");
    std::printf("%a %a ",x.l,x.h);
}
int main(){
    int n;
    while(std::scanf("%d",&n)==1){
        require(n==2||n==3,"n");
        Test t;
        auto q=t.q=get(),eps=t.eps=get(),l=get(),w=get();
        t.R=get();auto P=get(); t.e.P1=get();
        t.e.k=get();t.weight=get();
        t.f[0]=t.R;t.f[1]=P*sq(q)/2;t.f[2]=t.e.k*sq(q);
        t.qp[0]=t.ep[0]=1;
        for(int i=1;i<N;i++){
            t.qp[i]=t.qp[i-1]*q;
            t.ep[i]=t.ep[i-1]*eps;
        }
        for(int i=0;i<N;i++)t.mom[i]=get();
        auto H=t.mom[0];
        t.h=1+H;t.M=t.mom[1];t.V=t.mom[2];t.ms=H-t.M;
        t.quadratic(H);
        if(n==2){
            auto u=t.calc<0>(terms0);
            pairout(t.A+l*t.B+eps*u.eval(l,0));
        }else{
            auto u=t.calc<1>(terms1),v=t.calc<2>(terms2);
            pairout(t.A+l*t.B+eps*u.eval(l,w));
            pairout(t.A+w*t.B+eps*v.eval(l,w));
            auto [D,F,J]=t.difference(l,w-l);
            pairout((3-2*l)*t.A+D+F-(w-l)*J);
        }
        puts("");
    }
}
