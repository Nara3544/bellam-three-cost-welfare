#pragma once
#include "interval.hpp"
inline I shortCap(int m){
 constexpr int h[]={0,0,5651,5170,4906,4740,4626};
 need(m>=2&&m<=6,"small count");
 return I(h[m])/1000;
}
