#include "softfloat.hpp"
#include <cmath>
#include <cstdio>
using U=soft::U;
U state=0x00bb9e6310a57a81ULL;
U gen(){
    state^=state<<13;
    state^=state>>7;
    return state^=state<<17;
}
void agree(double a,double b,const char* description){
    if(soft::code(a)!=soft::code(b)){
        std::fprintf(stderr,"different %s: %a / %a\n",description,a,b);
        throw std::logic_error("different bits");
    }
}
void test(double x,double y){
    if(std::isfinite(x+y)) agree(soft::plus(x,y),x+y,"add");
    if(std::isfinite(x-y)) agree(soft::minus(x,y),x-y,"subtract");
    if(std::isfinite(x*y)) agree(soft::times(x,y),x*y,"multiply");
    if(x&&std::isfinite(1./x)) agree(soft::reciprocal(x),1./x,"reciprocal");
    agree(soft::root(std::abs(x)),std::sqrt(std::abs(x)),"sqrt");
    int a,b;
    agree(soft::scale(x,&a),std::frexp(x,&b),"frexp");
    if(a!=b) throw std::logic_error("scale exponent");
}
int main(){
    long n=0;
    // Extreme exponents, half-way cases on both sides of powers of two.
    for(int i=0;i<2047;++i)for(U f:{0ULL,1ULL,2ULL,0x7ffffffffffffULL,0x8000000000000ULL,0xfffffffffffffULL}){
        double x=soft::number(U(i)*soft::one+f);
        for(int d:{0,1,2,49,50,51,52,53,54,55,56,100}){
            test(x,std::ldexp(1.,i-1023-d));++n;
            test(-x,-std::ldexp(1.,i-1023-d));++n;
        }
    }
    for(int i=0;i<2000000;i++){
        U a=gen(),b=gen();
        if((a&~soft::sign)>=soft::infinity||(b&~soft::sign)>=soft::infinity)continue;
        test(soft::number(a),soft::number(b));++n;
    }
    std::printf("PASS finite pairs %ld add subtract multiply reciprocal square root and exponent\n",n);
}
