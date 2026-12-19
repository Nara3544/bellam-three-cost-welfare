"""First-switch identity with exact radial residual on nonstationary diagonals."""
from verify_switch import Q, ROOT, Seller, json, eval_raw_ordered, Dual
from verify_dilution import ordered_tree


def radial(s,K):
    # Differentiate the scaled root score S/(qx) in r, holding hazards fixed.
    x=s.Y[0]
    r=Dual(1/x-1,1)
    delta=(1+r)*(1/s.q-1)-sum(s.a)
    def rec(h,end):
        total=Dual(0)
        for i in range(1,end):
            if h<s.P[i]:
                t=s.P[i-1]-s.rho[i-1]*h
                total+=s.a[i-1]*(1-h/s.P[i])*rec(t,i)
        if end==s.k:
            return total
        D=r+1-h+sum(s.a[i-1]*(1-h/s.P[i]) for i in range(1,end))
        return K+(total-delta)/D
    return rec(Q(0),s.k).dv


def check(s,K):
    x=s.Y[0]
    u=s.a[0]
    R=1/x-1+u
    delta=s.d/x
    tree=ordered_tree(s)
    H=sum(w for v,w in tree)-1
    W=moment=Q(0)
    for v,w in tree:
        if v<s.c[1]:
            continue
        ell=(v-s.c[1])/(x*(1-u))
        W+=w
        moment+=w*(R+ell)/(R-u*ell)**2
    score,J,*_=eval_raw_ordered(s,K)
    value=radial(s,K)+H/s.q+K*W-delta*moment
    assert value==J[0]
    return score/s.q+H/s.q+K*W-delta*moment


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    data=json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                    parse_float=str)['exact_verified_witnesses']
    for k in (8,9,10):
        d=data[str(k)]
        s=Seller(list(map(Q,d['a_str'])),[Q(d['x_str'])]*(k-1))
        for key in ('K_upper_lo_str','K_upper_hi_str'):
            val=check(s,Q(d[key]))
            print(k,key,val*1000//1)
