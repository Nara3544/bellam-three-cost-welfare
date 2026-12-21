template<class T,std::size_t L> struct RadialStable {
 const std::array<T,L>& a;
 std::array<T,L+1> p,J,V,s,w;
 RadialStable(const std::array<T,L>& aa):a(aa),p{},J{},V{},s{},w{} {
   T P(one);
   for(std::size_t i=0;i<L;++i){
     p[i+1]=p[i]+a[i];
     V[i+1]=V[i]+a[i]*J[i];
     J[i+1]=J[i]+a[i]*P;
     P=P*(T(one)-a[i]);
   }
   for(int i=int(L)-1;i>=0;--i){
     s[i]=(s[i+1]+a[i])/(T(one)-a[i]);
     w[i]=w[i+1]+a[i]*s[i];
   }
 }
 struct ER{T e,dr;};
 ER eval(int i,T t,T r,T kp,bool rootchild=false)const{
   T b=r+p[i]+t,ib=inv(b),P(one);
   T n=w[i]-kp*V[i]-(s[i]+kp*J[i])*t, nr;
   for(int j=i-1;j>=0;--j){
     if(rootchild&&j==i-1){P=P*(T(one)-a[j]);continue;}
     T u=a[j]*P*(T(one)-t),g=mp(a[j]-u);
     auto c=eval(j,u,r,kp);
     n=n+g*c.e;nr=nr+g*c.dr;
     P=P*(T(one)-a[j]);
   }
   T v=n*ib;
   return {v,(nr-v)*ib};
 }
 ER both(T rad,T kval)const{
   const T Q=T(one)+s[0],kp=T(one)+kval;
   ER f{(T(one)+rad)*Q+(s[0]-kval)*p[L],Q};
   for(std::size_t i=0;i<L;++i){
      const ER t=eval(int(i),T(zero),rad,kp,true);
      f.e=f.e+a[i]*t.e;
      f.dr=f.dr+a[i]*t.dr;
   }
   return f;
 }
 T deriv(T r,T k)const{
   T ans=T(one)+s[0],kp=T(one)+k;
   for(std::size_t j=0;j<L;++j)ans=ans+a[j]*eval(int(j),T(zero),r,kp,true).dr;
   return ans;
 }
};
// I is the caller's outward interval, r0 must be a single exact dyadic point.
// Q.lo and pole_cut.hi are a true lower Q and upper last-positive-pole on the box.
I radial_stable_bracket(I B,I r0,I Q,I pole_cut,I existing){
  const I sc=hi(r0+hi(pole_cut)),q=lo(Q);
  I e;
  const I y=hi(pos(hi(B))/q);
  if(y.b<one.a){
    e=hi(sc*y/(two-y)); existing.a=std::max(existing.a,(r0-e).a);
  }
  e=hi(sc*pos(-lo(B))/(two*q));
  existing.b=std::min(existing.b,(r0+e).b);
  return existing; // Empty bracket (if a>b) can rule out stationarity.
}


