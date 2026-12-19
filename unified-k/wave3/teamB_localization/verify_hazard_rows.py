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
        ans=Q(0); direct=H
        for v,w in tree:
            if v<s.c[j]: continue
            alpha=(1-v)/(x*s.P[j])
            l=1-alpha
            val=Q(0) if v==1 else K-jet(s,K,v)[0]
            for i in range(1,j+1):
                g=s.a[i-1]*(1-(1-v)/(x*s.P[i]))
                t=s.c[i]-s.rho[i-1]*(v-s.c[i])
                n,dn=jet(s,K,t)
                p=x*s.P[i-1]*dn
                if i==j:
                    if v==1 and j>1:
                        p=p+s.a[j-2]*K*s.q*x/s.E(t)
                    direct+=w*(alpha*n-l*(1+b*alpha)*p)
                    val+=l*(n+b*alpha*p)
                else:
                    direct-=w*alpha*s.a[i-1]*s.P[j-1]/s.P[i]*(n-g*p)
                    val+=alpha*s.a[i-1]*s.P[j-1]/s.P[i]*(n-g*p)
            ans+=w*val
        expect=(differentiate(s,K,j)+score+s.q*x*H*(1/(s.q*x)-(1-b)))/(s.q*x*(1-b))
        if ans+direct!=J[j-1]: raise ValueError(j,ans+direct-J[j-1])
        if ans!=expect: raise ValueError(j,ans-expect)


if __name__=='__main__':
    data=json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                    parse_float=str)['exact_verified_witnesses']
    for k in (8,9,10):
        d=data[str(k)]
        s=Seller(list(map(Q,d['a_str'])),[Q(d['x_str'])]*(k-1))
        for key in ('K_upper_lo_str','K_upper_hi_str'):
            check(s,Q(d[key]))
            print('PASS',k,key)
