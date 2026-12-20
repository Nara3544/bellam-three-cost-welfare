"""Centered Taylor certificate for cut2 on a rational eight-dimensional box."""
from math import prod
from a2_hessian import AD, I, SCALE, CENTER, Q
from slack_check import Profile, Evaluation

def margin(a,x,K):
    q=prod(1-u for u in a)
    L=[(1-q*(1+x*sum(a)))/q]
    D=[1-x+x*sum(a[:i]) for i in range(8)]
    A=0
    out=1
    for i in range(7):
        h=K+A-L[i]/D[i]
        correction=0*x
        for j in range(i-1):
            z=a[j]*(1-prod(1-u for u in a[j+1:i]))
            B=x*z
            E=D[j+1]-B
            child=0
            for l in range(j):
                C=a[l]*x*(1-prod(1-u for u in a[l+1:j])*(1-a[j]+z))
                child+=L[l]*C*C/(D[l+1]*D[l+1])
            correction+=B*(L[j]*B/D[j+1]+child)/E
        out-=q*x*a[i]*(h-correction/D[i])
        A+=a[i]*(K-L[i]/D[i+1])
        L.append((1-a[i])*L[i]+a[i]*K*D[i+1])
    return out

def evaluate(c,r):
    y=[AD.var(i,I.bounds(v-r,v+r)) for i,v in enumerate(c)]
    return margin(y[:7],y[7],AD(I.bounds(K,K)))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    K=Q(204903,45097)
    c=[Q(round(v*10**8),10**8) for v in CENTER]
    for a,x in [(c[:7],c[7]),([Q(i,20) for i in range(1,8)],Q(3,4))]:
        assert margin(a,x,K)==Evaluation(Profile(a,x),K).margin
    mid=evaluate(c,0)
    norm=lambda v:max(-v.lo,v.hi)
    for n in [14000]:
        r=Q(1,n)
        J=evaluate(c,r)
        lb=mid.v.lo-r*sum(map(norm,mid.g))-r*r*sum(norm(v) for row in J.H for v in row)/2
        assert lb*10**12 >= 2673*SCALE
        print("PASS cut2 radius",r,"margin trillionths",lb*10**12//SCALE)

    from a2_hessian import margins
    assert min(margins(mid.H))>0
    for n in [5000]:
        r=Q(1,n)
        J=evaluate(c,r)
        err=sum(norm(J.H[i][j]-mid.H[i][j]) for i in range(8) for j in range(8))
        lb=mid.v.lo-r*sum(map(norm,mid.g))-r*r*err/2
        assert lb*10**12 >= 381784*SCALE
        print("PASS centered curvature",r,lb*10**12//SCALE)
