// Rational trial points. The odds cap is tested on the untruncated
// binary recursion. No value atlas or optimization certificate is needed.
#include "arithmetic.hpp"
using namespace cert;
namespace {
template<size_t n> void test(const int (&v)[n], I cap){
   I q[n],a[n];
   q[0]=I(v[0])/10000000;
   I C=1+q[0];
   for(size_t j=1;j<n;j++){
     a[j]=I(v[j])/10000000;
     require(a[j].l>0&&a[j].h<1,"step");
     q[j]=q[j-1]+a[j];C/=1-a[j];
   }
   I S=1+q[n-1],d=C-S;
   require(q[0].l>0&&d.l>0,"radius");
   auto expand=[&](auto &self,int j,I t)->I{
      if(j==0)return -d;
      I next=a[j]*(1-t);
      return self(self,j-1,t+next)+a[j]*t*(cap+self(self,j-1,next)/(q[j-1]+next));
   };
   I excess=expand(expand,n-1,1)-S;
   if(excess.l<=0){std::fprintf(stderr,"k=%zu U-S %.15g %.15g\n",n,excess.l,excess.h);}
   require(excess.l>0,"cap");
   std::printf("PASS k=%zu cap %.8f, U-S lower %.10g\n",n,cap.mid(),excess.l);
}
}
int main(){
   test({908933, 476068, 598431, 692004, 760615, 813456, 857652, 898063},I(45437)/10000);
   test({855575, 362519, 445392, 513845, 567005, 608379, 641804, 670197, 695638, 719692},I(4433)/1000);
   test({798810, 244391, 288997, 329050, 363092, 391303, 414649, 434234, 451013, 465741, 479001, 491246, 502845, 514115},I(4313)/1000);
   test({739354, 123013, 136558, 149658, 162022, 173466, 183907, 193347, 201841, 209479, 216357, 222576, 228226, 233390, 238140, 242539, 246639, 250487, 254123, 257582, 260895, 264090, 267191, 270221, 273203, 276158},I(4181)/1000);
}
