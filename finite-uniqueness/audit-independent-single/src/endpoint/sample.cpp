#include "endpoint/form.hpp"
using namespace endpoint;
bool dump(const Mat&m) {
 for(auto x:{m.a,m.b,m.c}){
   auto z=x.range();
   printf(" %.17g %.17g",z.l,z.h);
 }
 return true;
}
int main(){
 envcheck();
 // Eight feasible interiors or corners and four independent s values.
 double points[][3]={{.018,.35,.0008},{.03,.4,.004},{.057,.43,.032},{.10,.46,.062},
                     {.131,.704,0},{.205,.72,.048},{.259,.83,.034},{41./128,.91,.067}};
 for(auto &x:points){
   Core z(x[0],x[1],x[2]);
   for(int k:{403,436})for(bool m:{true,false}){
     Proof a(z,I(k)/100,m);
     need(a.kernel(),"sample");
     int i=0;
     for(double f:{.001,.24,.67,.997}){
       double s=f+(1-f)*z.rq.c.mid();
       double factor=(x[0]*(1-s)>.5*s)?1.25:1.;
       printf("%.17g %.17g %.17g %d %d %d %.17g %.17g",x[0],x[1],x[2],k,m,i++,s,factor);
       auto v=z.z.range();
       printf(" %.17g %.17g",v.l,v.h);
       dump(a.D);dump(a.R);
       for(auto&t:a.ctrl)dump(t);
       a.depths(s,factor,dump);
       puts("");
     }
   }
 }
}

