from fractions import Fraction as F
from random import Random

def baseline(a,r,k):
    P=F(1)
    for x in a: P *= 1-x
    Q=1/P; A=sum(a); d=(1+r)*(Q-1)-A; d1=Q-1
    def tree(i,t,root=False):
        D=r+sum(a[:i])+t
        gg=F(1); hh=1/D; ggr=F(0); hhr=-1/D**2; product=F(1)
        for j in range(i-1,-1,-1):
            if root and j==i-1:
                product *= 1-a[j]; continue
            v=a[j]*product*(1-t); g=a[j]-v
            G,H,Gr,Hr=tree(j,v)
            gg+=g*G/D; hh+=g*H/D
            ggr+=g*(Gr-G/D)/D; hhr+=g*(Hr-H/D)/D
            product*=1-a[j]
        return gg,hh,ggr,hhr
    G=F(0); H=F(0); Gr=F(0); Hr=F(0)
    for j,q in enumerate(a):
        g0, h0, gr, hr=tree(j,F(0),True)
        G+=q*g0; H+=q*h0; Gr+=q*gr; Hr+=q*hr
    return (1+r)*Q + d*H-k*G, Q + d1*H + d*Hr - k*Gr

def exact_stable(a,r,k):
    n=len(a); p=[F(0)]*(n+1); J=p[:]; V=p[:]; s=p[:]; w=p[:]
    P=F(1)
    for i,x in enumerate(a):
        p[i+1]=p[i]+x;V[i+1]=V[i]+x*J[i];J[i+1]=J[i]+x*P;P*=1-x
    for i in range(n-1,-1,-1):
        s[i]=(s[i+1]+a[i])/(1-a[i]);w[i]=w[i+1]+a[i]*s[i]
    kp=k+1
    def rec(i,t,root=False):
        D=r+p[i]+t;N=w[i]-kp*V[i]-(s[i]+kp*J[i])*t;Nr=F(0);P=F(1)
        for j in range(i-1,-1,-1):
            if root and j==i-1:
                P*=1-a[j];continue
            u=a[j]*P*(1-t);g=a[j]-u
            assert g>=0
            E,Er=rec(j,u)
            N+=g*E;Nr+=g*Er;P*=1-a[j]
        E=N/D
        return E,(Nr-E)/D
    q=1+s[0]
    pairs=[rec(i,F(0),True) for i in range(n)]
    v=(1+r)*q+(s[0]-k)*p[-1]+sum(x*t[0] for x,t in zip(a,pairs))
    b=q+sum(x*t[1] for x,t in zip(a,pairs))
    return v,b,q,w[0]/s[0]

def evaluate(a,r,k):
    D,B,Q,t=exact_stable(a,r,k)
    assert (D,B)==baseline(a,r,k)
    return B,Q,t

def test():
    rnd=Random(7051); tests=0; checks=0
    for n in range(1,9):
        for _ in range(12):
            a=[F(rnd.randrange(1,91),700) for i in range(n)]
            r=F(rnd.randrange(1,251),200)
            k=F(rnd.randrange(1,1840),400)
            B,Q,t=evaluate(a,r,k)
            if B >= 0:
                y=B/Q
                if y<1:
                    L=r-(r+t)*y/(2-y)
                    if n <= 7 and L>0:
                        assert exact_stable(a,L,k)[1]<=0
                        checks+=1
            elif n <= 7:
                U=r+(r+t)*(-B)/(2*Q)
                assert exact_stable(a,U,k)[1]>=0
                checks+=1
            tests+=1
    print('PASS exact residual plus slope equality',tests,'and exact left/right root sign bounds',checks)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable exact proof assertions')
    test()
