inline I operator+(I a,I b){return {dy::lowerAdd(a.l,b.l),dy::upperAdd(a.h,b.h)};}
inline I operator-(I a,I b){return {dy::lowerAdd(a.l,-b.h),dy::upperAdd(a.h,-b.l)};}
inline I operator*(I a,I b){
 using dy::lowerMul;using dy::upperMul;
 if(a.l>=0)return {lowerMul(b.l<0?a.h:a.l,b.l),upperMul(b.h<0?a.l:a.h,b.h)};
 if(a.h<=0)return {lowerMul(b.h<0?a.h:a.l,b.h),upperMul(b.l<0?a.l:a.h,b.l)};
 if(b.l>=0)return {lowerMul(a.l,b.h),upperMul(a.h,b.h)};
 if(b.h<=0)return {lowerMul(a.h,b.l),upperMul(a.l,b.l)};
 return {min(lowerMul(a.l,b.h),lowerMul(a.h,b.l)),max(upperMul(a.l,b.l),upperMul(a.h,b.h))};
}
inline I operator*(I a,double b){return a*I(b);}
inline I operator*(double a,I b){return b*a;}
inline I inv(I a){need(a.l>0,"denominator");return {dy::lowerDiv(1,a.h),dy::upperDiv(1,a.l)};}
inline I operator/(I a,I b){return a*inv(b);}
inline I sq(I a){return {max(0.,dy::lowerMul(a.mig(),a.mig())),dy::upperMul(a.mag(),a.mag())};}
