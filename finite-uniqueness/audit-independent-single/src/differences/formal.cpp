#include "export.hpp"
using namespace dif;
int main(int argc,char**argv){
 init();
 auto a=[&](int i,int fallback){return i<argc?std::atoi(argv[i]):fallback;};
 int n=a(1,8),g=a(2,4),d=a(3,11),m=a(4,64),j=a(5,36);
 auto z=estimate();
 geometry(z[0],z[1],m,j);
 Formal v(n,g,d,z);v.produce();if(argc>6)dump(std::fopen(argv[6],"w"),v,a(7,6));finish();
}
