#pragma once
#include "corridor.hpp"
namespace sweep {
struct Parts{
 // Columns I, I-q U, E, E+q G, E+2q G+q^2 H.
 I b[5][2][5]{},curv[2][2]{},r[5][2]{};
 I den,den4,invZ;
 Parts(I z,I d,I t){
#include <sweep_form.inc>
    I u=1-d,a=z*d;
    r[0][1]=inv(u);
    r[2][1]=1+a;r[2][0]=-d;
    r[3][0]=-d;r[3][1]=-inv(u);
    r[4][0]=-1;
    den=inv(cube(1-d*t));den4=den/(1-d*t);invZ=inv(sq(z));
 }
 I apply(int id,int basis,const Measure&m,I Y,bool root)const{
    const I*l=b[id][basis];I v=root?r[id][basis]:I(0);
    return v+l[0]*m.h+l[1]*Y+l[2]*m.m+l[3]*m.t2+l[4]*m.t3*den;
 }
 I value(int id,const Measure&m,I Y,bool root,I K,I U)const{
    return K*apply(id,0,m,Y,root)+U*invZ*apply(id,1,m,Y,root);
 }
};
}
