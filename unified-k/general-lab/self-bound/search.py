"""Floating-point maximisation of the bound (3). Evidence only.

Usage: python3 -B search.py k j [lower bound on 1-Q]
"""
import numpy as np,sys,time
np.seterr(all='ignore')
from scipy.optimize import minimize
cap={9:4.48146,10:4.433,11:4.396,12:4.364,13:4.337}
def R(x,N,l,T,parts=False,mass=0.):
    x0,x1,x2=x[:3];b=1/(1+np.exp(x0));r=1/(1+np.exp(-x1));w=b*r;t=1+np.exp(x2)
    a=1/(1+np.exp(-x[3:3+N]));Y=(1-b)*np.exp(-.1*np.cumsum(x[3+N:3+2*N]**2))   # b=c_l, profits <=1-b nonincreasing
    P=np.r_[1,np.cumprod(1-a)];q=P[-1];C=1/q;S=np.r_[0,np.cumsum(a*Y)];s=1-Y[0]
    U=1-P[:-1]*Y;D=1-Y+S[:-1]-w;m=C-1-S[-1]+w;A=1-w/s
    z=T*A*U/m;co=np.log(t) if l>=99 else l*(1-t**(-1./l))
    be=(T*D-m+T*w*np.maximum(0,z-t)/t*co)/(U-w);v=q*np.dot(a*Y,be)
    if parts:return dict(v=round(float(v),5),b=round(b,4),r=round(r,3),t=round(t,3),C=round(C,3),be=np.round(be[[0,N//2,-1]],2),a=np.round(a,3),Yr=np.round(Y/(1-b),4))
    pen=0
    for n in(T*(b-w)-m,q*(1-r)-.345,C-(T+1)/T,(T+1)*S[-1]-C,A*b*T-t*m,w-mass/(1-mass)*m/T):pen+=min(0,n)
    return v+20*pen
k=int(sys.argv[1]);l=int(sys.argv[2]);mass=float(sys.argv[3]) if len(sys.argv)>3 else 0.;T=cap[k];N=k-1-l;r=(-9,None);t0=time.time();s=0
while time.time()-t0<35:
    g=np.random.default_rng(s);s+=1;x=np.r_[2.4+g.normal()*.3,-2+g.normal(),g.normal()*.5,np.log(.55/N)+g.normal(size=N)*.3,abs(g.normal(size=N))*.3*(s%2)]
    for _ in range(3):x=minimize(lambda z:-R(z,N,l,T,mass=mass),x,method="L-BFGS-B",options=dict(maxiter=150)).x
    f=R(x,N,l,T,mass=mass)
    if f>r[0]:r=(f,x)
print("k",k,"l",l,"mass",round(mass,4),"starts",s,R(r[1],N,l,T,True),flush=True)
