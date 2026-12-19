"""Exact forward versus fixed-coordinate hazard differentiation."""
from verify_adjacent import Q, ROOT, Seller, json, ordered_tree, jet
from verify_switch import differentiate
from verify_endpoint import eval_raw_ordered


def check(s,K):
    x=s.Y[0]
    tree=ordered_tree(s)
    H=sum(w for v,w in tree)-1
    score,J,*_=eval_raw_ordered(s,K)
    for j,b in enumerate(s.a,1):
        y=s.Y[j-1]/x
        ans=Q(0); direct=H
        W=e=Q(0)
        for v,w in tree:
            if v<s.c[j]: continue
            alpha=(1-v)/(x*s.P[j])
            l=y-alpha
            val=Q(0) if v==1 else K-jet(s,K,v)[0]
            direct+=w*(1-y)*val
            val*=y
            if v<1:
                W+=w
                e+=w*l
            for i in range(1,j+1):
                g=s.a[i-1]*(s.Y[i-1]/x-(1-v)/(x*s.P[i]))
                t=s.c[i]-s.rho[i-1]*(v-s.c[i])
                n,dn=jet(s,K,t)
                p=x*s.P[i-1]*dn
                if i==j:
                    if v==1 and j>1 and s.Y[j-2]==s.Y[j-1]:
                        p=p+s.a[j-2]*K*s.q*x/s.E(t)
                    direct+=w*((1-y+alpha)*n-l*(1+b*alpha)*p)
                    val+=l*(n+b*alpha*p)
                else:
                    direct-=w*alpha*s.a[i-1]*s.P[j-1]/s.P[i]*(n-g*p)
                    val+=alpha*s.a[i-1]*s.P[j-1]/s.P[i]*(n-g*p)
            ans+=w*val
        U=s.E(s.c[j])/(s.q*x)
        tail=sum(a*z/x for a,z in zip(s.a[j:],s.Y[j:]))
        if e+U*W!=tail: raise ValueError(j,e,U,W,tail)
        expect=(differentiate(s,K,j)+score+s.q*x*H*(1/(s.q*x)-y*(1-b)))/(s.q*x*(1-b))
        if ans+direct!=J[j-1]: raise ValueError(j,ans+direct-J[j-1])
        if ans!=expect: raise ValueError(j,ans-expect)


if __name__=="__main__":
    count=0
    for m in range(2,9):
        for mask in range(1<<(m-1)):
            y=[Q(4,5)]
            for i in range(m-1):
                y.append(y[-1]-Q((mask>>i)&1,100))
            check(Seller([Q(3+i,100) for i in range(m)],y),Q(9,2))
            count+=m
    print("PASS",count)
