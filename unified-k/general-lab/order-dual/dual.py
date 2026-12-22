#!/usr/bin/env python3
"""Floating dual of README section 2 (j=2). Evidence only, not a certificate."""
import sys, time
import numpy as np
CAPS={9:4.48146,10:4.433,11:4.396}

def rewards(o,T,N,n,ny):
    s,w,t,q,m=o
    P=np.exp(np.linspace(0,np.log(q),n+1));Y1=1-s
    Y=Y1*(1-np.linspace(0,1,ny)**1.7)            # descending, Y[0]=Y1
    A=1-w/s;kap=2*(1-t**-.5)
    Pu=P[:,None,None];a=np.clip(1-P[None,:,None]/Pu,0,1);y=Y[None,None,:]
    U=1-Pu*y;phi=np.maximum(0,T*A*U/m-t)/t*kap;out=[]
    for i in range(N):
        S=0 if i==0 else Y1*i*(1-Pu**(1/i))
        x=np.broadcast_to(q*a*y*(T*(1-y+S-w)-m+T*w*phi)/(U-w),(n+1,n+1,ny)).copy()
        x[np.tril_indices(n+1,-1)]=-1e9
        if i==0:x[:,:,1:]=-1e9
        out.append(x)
    return P,Y,np.broadcast_to(a*y,out[0].shape),out

def inner(nu,Rt,Y,ay,r):
    n=ay.shape[0]-1;ny=len(Y);N=len(r);V=np.full((n+1,ny),-1e18);V[n]=0;arg=[]
    for i in range(N-1,-1,-1):
        c=r[i]+nu*ay+V[None];g=c.max(1);v=c.argmax(1)
        b=np.zeros((n+1,ny),int);cur=np.full(n+1,ny-1)
        if i:
            for j in range(ny-1,-1,-1):
                cur=np.where(g[:,j]>=g[np.arange(n+1),cur],j,cur);b[:,j]=cur
        V=np.take_along_axis(g,b,1);arg.append((v,b))
    u=cap=0;R=0.;path=[]
    for v,b in arg[::-1]:
        y=b[u,cap];x=v[u,y];R+=ay[u,x,y];path.append((x,Y[y]));u,cap=x,y
    return V[0,0]-nu*Rt,R-Rt,path

def dual(o,T,N,n=40,ny=30,its=12,lo=0.,hi=8.):
    P,Y,ay,r=rewards(o,T,N,n,ny);Rt=1/o[3]-1+o[1]-o[4];best=(9e9,0,None)
    for _ in range(its):
        nu=(lo+hi)/2;v,g,path=inner(nu,Rt,Y,ay,r)
        if v<best[0]:best=(v,nu,[(round(float(P[x]),4),round(float(y),4)) for x,y in path])
        if g>0:hi=nu
        else:lo=nu
    return best

def mlow(s,w,q,N):return 1/q-1+w-(1-s)*N*(1-q**(1/N))
def slack(o,T,N):
    s,w,t,q,m=o;R=1/q-1+w-m
    return min(T*(s-w)-m,q*(1-w/s)-.345,1/q-(T+1)/T,(T+1)*R-1/q,T*(s-w)/m-t,m-mlow(s,w,q,N),w,t-1)

def main():
    if sys.argv[1]=='point':
        for o in [(.08639,.002665,1.6262,.59432,.23073),(.0544,.0003,1.0195,.601,.2372)]:
            for n in (40,80):
                b=dual(o,CAPS[9],6,n);print(o,n,round(float(b[0]),5),'nu',round(b[1],3),b[2])
        return
    from scipy.optimize import minimize
    k,seed,sec=int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]);T=CAPS[k];N=k-3
    rng=np.random.default_rng(seed);t0=time.time();best=(-9,None);starts=0
    def draw():
        while True:
            s=np.exp(rng.uniform(np.log(.0056),0));w=s*rng.uniform()**rng.choice([1,3,8]);q=rng.uniform(.345,T/(T+1))
            a,b=mlow(s,w,q,N),T*(s-w)
            if b<=a:continue
            m=a+(b-a)*rng.uniform()**rng.choice([1,3]);o=(s,w,(b/m)**rng.uniform(),q,m)
            if slack(o,T,N)>=0:return o
    def dec(x):
        s=1/(1+np.exp(x[0]));w=s/(1+np.exp(-x[1]));q=1/(1+np.exp(-x[3]))
        return s,w,1+np.exp(x[2]),q,mlow(s,w,q,N)+x[4]**2
    def ob(x):
        o=dec(x);c=slack(o,T,N)
        return 5+min(50,-c) if c<-1e-9 else -dual(o,T,N,20,15,9)[0]
    while time.time()-t0<sec:
        s,w,t,q,m=max((draw() for _ in range(12)),key=lambda o:dual(o,T,N,10,8,6)[0])
        x=[np.log(1/s-1),np.log(w/(s-w)+1e-9),np.log(t-1+1e-6),np.log(q/(1-q)),max(0,m-mlow(s,w,q,N))**.5]
        z=minimize(ob,x,method='Nelder-Mead',options=dict(maxfev=300,fatol=1e-5,xatol=1e-3));starts+=1
        if -z.fun>best[0]:best=(-z.fun,dec(z.x))
    b=dual(best[1],T,N,80,50)
    print('k',k,'starts',starts,'coarse',round(float(best[0]),5),'fine',round(float(b[0]),5),'nu',round(b[1],3),[round(float(v),4) for v in best[1]])
if __name__=='__main__':main()
