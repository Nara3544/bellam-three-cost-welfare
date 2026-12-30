// Open the entire sublevel K<=91/20.  The test examples in capK
// have no role in this start box (valid for stationary points).
#pragma once
#include "gates.hpp"
inline Chamber broad_start(int m,bool finite){
 Chamber b{};
 b.r=I(.0149,.33);b.A=I(.329,.97);b.x=I(0,.25);
 b.K=I(.5,(I(91)/20).h);b.m=finite?m:0;
 return b;
}
#define start broad_start
#include "traverse.hpp"
#include "cover.hpp"
#undef start
