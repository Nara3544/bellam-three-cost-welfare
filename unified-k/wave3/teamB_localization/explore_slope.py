from scipy.optimize import differential_evolution
from math import prod

def ratio(a,K):
    P=prod(1-t for t in a)
    B=sum(a)
    C=1/P-1
    if C>=K:return 0
    r=(C-B)/(K-C)
    S=b=0
    p=1
    for t in a[:-1]:
        h=P/(p*(1-t))
        u=r+b+t*h
        S+=h/(1-a[-1])*t*t*(1-h)*((1-p)/(r*u)+p/u**2)
        b+=t
        p*=1-t
    return S*(r+B)

if __name__=='__main__':
    for K in [4.63,5.17,6.73]:
        for m in [2,3,5,9]:
            z=differential_evolution(lambda a:-ratio(a,K),[(0.00001,0.65)]*m,seed=413,maxiter=150)
            print(K,m,-z.fun,z.x.round(4))

def coarse(z,K):
    from math import exp,log
    b,t,h=z
    C=exp(b)/(1-t)/h-1
    B=b+t-log(h)
    if C>=K:return 0
    r=(C-B)/(K-C)
    u=r+b+t*h
    p=max(0,1-b)
    return (B*B-t*t)/2*(r+B)*t*((1-p)/(r*u)+p/u**2)
