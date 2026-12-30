#pragma once
#include "interval.hpp"
namespace fixed {
using std::vector;
inline I thr(int n){return I(n)/1000;}
inline I imax(I x,I y){return {max(x.l,y.l),max(x.h,y.h)};}
inline I imin(I x,I y){return {min(x.l,y.l),min(x.h,y.h)};}
inline I join(I x,I y){return {x.l,y.h};}
inline I unit(I x){return cap(x,I(0,1));}

struct Proposal {
 int low,high;
 vector<int> rows,cols;
 vector<vector<int>> u;
};
inline const Proposal choices[]={
#include "data.inc"
};
constexpr int count=std::size(choices);
struct Triple {I x,g,y;};
inline Triple operator+(Triple a,Triple b){return {a.x+b.x,a.g+b.g,a.y+b.y};}
inline Triple operator-(Triple a,Triple b){return {a.x-b.x,a.g-b.g,a.y-b.y};}
inline Triple operator*(I c,Triple a){return {c*a.x,c*a.g,c*a.y};}
inline Triple both(I a){return {a,a,a};}
inline Triple square(I x,I y){return {sq(x),x*y,sq(y)};}
inline Triple hull(Triple x,Triple y){return {hull(x.x,y.x),hull(x.g,y.g),hull(x.y,y.y)};}

// U(t,w) is linear by parts in t and in w, U(t,0)=0. p=U/w.
struct Surface {
 int n,m;
 vector<I> T,W;
 vector<vector<I>> U,P,S;
 I rbox;
 explicit Surface(int id) {
    auto &a=choices[id]; n=a.rows.size();m=a.cols.size();
    rbox=join(thr(a.low),thr(a.high));rbox.high(41./128);
    need(n>=2&&m>=1&&int(a.u.size())==n&&a.rows.front()==0&&a.rows.back()==1000&&a.cols.back()==1000,"table");
    W.push_back(0);
    for(int j=1;j<=m;++j){
       W.push_back(thr(a.cols[j-1]));
       need(W[j].l>W[j-1].h,"col order");
    }
    for(int i=0;i<n;++i){
       T.push_back(thr(a.rows[i]));
       need((!i||T[i].l>T[i-1].h)&&int(a.u[i].size())==m,"row order");
       U.emplace_back(m+1);P.emplace_back(m+1);S.emplace_back(m+1);
       for(int j=1;j<=m;++j){
          need(a.u[i][j-1]>=(j==1?0:a.u[i][j-2]),"width monotonicity");
          U[i][j]=I(a.u[i][j-1])/1000000;
          P[i][j]=U[i][j]/W[j];
          if(i)S[i-1][j]=(P[i][j]-P[i-1][j])/(T[i]-T[i-1]);
       }
       P[i][0]=P[i][1];if(i)S[i-1][0]=S[i-1][1];
    }
 }
 // Convex interpolation with interval weights. Use corners to avoid dependency.
 static I blend(I x,I y,I t){
    if(x.h<=y.l)return join(x+t.l*(y-x),x+t.h*(y-x));
    if(y.h<=x.l)return join(x+t.h*(y-x),x+t.l*(y-x));
    return hull(x,y);
 }
 template<class F> void segments(I t,const vector<I>&s,F f)const{
    for(int i=1;i<int(s.size());i++) {
       if(t.l>s[i].h)continue;
       if(t.h<s[i-1].l)break;
       I a=cap(t,join(s[i-1],s[i]));
       f(i,a,unit((a-s[i-1])/(s[i]-s[i-1])));
    }
 }
 template<class F> void axis(I w,F f)const{
    // Interpolation of p uses the coefficient W[j]/w times the coefficient of U.
    segments(w,W,[&](int j,I a,I t){
      I h=j==1?I(1):unit(t*W[j]/a);
      f(j,h);
    });
 }
 I value(I t,I w)const{
    bool first=true; I res;
    axis(w,[&](int j,I h){
      segments(t,T,[&](int i,I,I b){
        I u=blend(P[i-1][j-1],P[i-1][j],h);
        I v=blend(P[i][j-1],P[i][j],h);
        I val=blend(u,v,b);
        res=first?val:hull(val,res);first=false;
      });
    });
    need(!first,"surface");return pospart(res);
 }
 I slope(I t,I w)const{
    bool first=true;I res;
    axis(w,[&](int j,I h){
      segments(t,T,[&](int i,I,I){
         I v=blend(S[i-1][j-1],S[i-1][j],h);
         res=first?v:hull(v,res);first=false;
      });
    });
    need(!first,"slope");return res;
 }
 I before(I t,I w,I lim)const{
   I p=value(t,w);
   if(w.l>0&&lim.h<w.l) {
      // Only the upper bound on U(t,prev)/w is needed.
      I v=value(t,lim.h)*lim.h/w;
      return {0,min(p.h,v.h)};
   }
   return {0,p.h};
 }
 Triple correction(I t,I w,I A,I Z,I a,I lim)const {
   I out=unit(t+w);
   I p=value(out,w);
   I f=slope(hull(t,out),w)/A;
   if(a.l>0&&w.l>0) {
     I fd=(p-before(t,w,lim))/a;
     f=I(max(f.l,fd.l));
   }else f=I(f.l);
   return {a*p/sq(Z),p/Z,f};
 }
};
inline void checks(){
 envcheck();
 need(choices[0].low==18&&choices[count-1].high>=321,"coverage");
 for(int i=0;i<count;i++){
    need(choices[i].high>choices[i].low&&(!i||choices[i-1].high==choices[i].low),"adjacent r");
    Surface s(i);
 }
}
} // namespace fixed
