#pragma once
#include "arithmetic.hpp"
namespace cert {
struct PairJet{
 I y,x,b;
 PairJet(I a=0,I c=0,I d=0):y(a),x(c),b(d){}
 PairJet(double a):y(a){}
};
inline PairJet operator+(PairJet j, PairJet k){return {j.y+k.y,j.x+k.x,j.b+k.b};}
inline PairJet operator-(PairJet j, PairJet k){return {j.y-k.y,j.x-k.x,j.b-k.b};}
inline PairJet operator-(PairJet j){return {-j.y,-j.x,-j.b};}
inline PairJet operator*(PairJet j, PairJet k){return {j.y*k.y,j.x*k.y+j.y*k.x,j.b*k.y+j.y*k.b};}
inline PairJet operator/(PairJet j,PairJet k){
 I y=j.y/k.y; return {y,(j.x-k.x*y)/k.y,(j.b-k.b*y)/k.y};
}
inline PairJet sq(PairJet j){return {sq(j.y),2*j.y*j.x,2*j.y*j.b};}
}
