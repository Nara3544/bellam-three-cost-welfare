#pragma once
// Independent binary64 operations for the exact-integer replay.
// Finite input doubles are storage only. No IEEE arithmetic here.
#include <bit>
#include <cstdint>
#include <stdexcept>
#include <utility>
namespace soft {
using U=std::uint64_t;
using W=__uint128_t;
constexpr U sign=U(1)<<63, one=U(1)<<52, infinity=U(2047)<<52;
inline U code(double x){return std::bit_cast<U>(x);}
inline double number(U x){return std::bit_cast<double>(x);}
inline int rank(U x){return 63-std::countl_zero(x);}
struct Parts {
  U m; int e;
  explicit Parts(U raw) {
    int field=int((raw>>52)&2047);
    if(field==2047)throw std::overflow_error("nonfinite operand");
    // abs(x) = m * 2^e
    m=(raw&(one-1))+(field?one:0);
    e=(field?field:1)-1075;
  }
};
inline double put(U s,U m,int e){
    if(e>971)throw std::overflow_error("exponent overflow");
    U raw=(U(e+1074)<<52)+m;
    if(raw>=infinity)throw std::overflow_error("value overflow");
    return number(s|raw);
}
inline double pack(U s,W m,int e){
    // m has at most 107 bits. Keep 53 bits, except at gradual underflow.
    if(!m)return number(s);
    U high=U(m>>64);
    int b=high?64+rank(high):rank(U(m));
    int shift=b-52;
    if(e+shift< -1074)shift=-1074-e;
    if(shift>=108)return number(s);
    if(shift<=0)return put(s,U(m)<<(-shift),e+shift);
    U v=U(m>>shift);
    W half=W(1)<<(shift-1);
    W tail=m-(W(v)<<shift);
    v+=tail>half||(tail==half&&(v&1));
    return put(s,v,e+shift);
}
inline double plus(double x,double y){
    U a=code(x),b=code(y);
    if((a&~sign)<(b&~sign))std::swap(a,b);
    Parts u(a),v(b);
    if(!u.m)return number((a&b)&sign);
    int gap=u.e-v.e;
    if(gap>=55||!v.m)return number(a);
    W p=W(u.m)<<gap;
    bool opposite=(a^b)&sign;
    if(opposite&&p==v.m)return number(0);
    return pack(a&sign,opposite?p-v.m:p+v.m,v.e);
}
inline double minus(double x,double y){return plus(x,number(code(y)^sign));}
inline double times(double x,double y){
    U a=code(x),b=code(y),s=(a^b)&sign;
    Parts u(a),v(b);
    return pack(s,W(u.m)*v.m,u.e+v.e);
}
inline double reciprocal(double x){
    U a=code(x);
    Parts u(a);
    if(!u.m)throw std::overflow_error("zero reciprocal");
    int hi=-u.e-rank(u.m)-int((u.m&(u.m-1))!=0);
    int e=hi-52;
    if(e< -1074)e=-1074;
    int shift=-u.e-e;
    if(shift<0||shift>105)throw std::overflow_error("reciprocal shift");
    W top=W(1)<<shift;
    U v=U(top/u.m);
    U twice=U(top-W(v)*u.m)*2;
    v+=(twice>u.m||(twice==u.m&&(v&1)));
    return put(a&sign,v,e);
}
inline double root(double x){
    U a=code(x);
    Parts u(a);
    if(!u.m)return x;
    if(a&sign)throw std::overflow_error("negative square root");
    int hi=u.e+rank(u.m);
    int e=(hi-(hi<0))/2-52;
    int shift=u.e-2*e;
    if(shift<0||shift>105)throw std::overflow_error("sqrt shift");
    W top=W(u.m)<<shift;
    U v=one*2;
    for(;;){
        U w=(v+U(top/v))/2;
        if(w>=v)break;
        v=w;
    }
    if(W(v)*v>top||W(v+1)*(v+1)<=top)throw std::overflow_error("sqrt floor");
    if(top-W(v)*v>v)++v;
    return put(0,v,e);
}
inline double scale(double x,int* n){
    U a=code(x);Parts u(a);
    if(!u.m){*n=0;return x;}
    int b=rank(u.m);
    *n=u.e+b+1;
    return put(a&sign,u.m<<(52-b),-53);
}
} // namespace soft

