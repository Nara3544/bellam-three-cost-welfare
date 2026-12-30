#pragma once
#include "gates.hpp"
inline void checkGain(I r,I A){
 I a=A.h,y=r.l;
 I J=sq(a)/4-a*y/2+sq(y)*logI(1+a/y)/2;
 need(((a+J)*3).h<2,"G upper bound");
}
