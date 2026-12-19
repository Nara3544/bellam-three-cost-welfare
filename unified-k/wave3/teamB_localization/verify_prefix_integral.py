"""Check lower bounds against exact adjoints, without using stationarity."""
from verify_adjacent import Q, ROOT, Seller, bounds, ordered_tree, json
from verify_first_rational import log_lower, log_upper


def check(s,K):
    r=1/s.Y[0]-1
    delta=s.d/s.Y[0]
    H=sum(w for v,w in ordered_tree(s))-1
    A=sum(s.a)
    u=s.a[0]
    R=r+u
    P=total=Q(0)
    count=[0,0,0]
    for j,old,new,lower in bounds(s,K):
        a,b=s.a[j-1:j+1]
        P+=a
        total+=P*lower
        if P>=1:continue
        D=r+P
        U=D+b
        T=A-P-b
        L=log_lower(P/r)
        M=log_lower(T/U)
        if D*P<=r*(1-P):
            base=delta*(P*P/r/D**2+L-P/D)-K*(1+A+A*A/4)*(2*(P-r*L)+b*P/D)
            assert base<=total
            count[0]+=1
        loss=K*max(0,D*(P-u)-R*(1-P+u))*P/(1-P+u)
        if loss>=delta:continue
        gain=P*P/r/D**2+2*(L-P/D)
        first=u*(u/r/R+1/r**2-(1-u)/R**2)-u*u/r/R**2-2*(log_upper(u/r)-u/R)
        tail=P*b*((1+U)*M-T)/D**2
        penalty=K*((1+A-r*H)*2*(P-r*L)+(1+T-U*M)*b*P/D)
        assert (delta-loss)*(gain+first+tail)-penalty<=total
        count[1+int(loss>0)]+=1
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    data=json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                    parse_float=str)['exact_verified_witnesses']
    totals=[0,0,0]
    for k in (8,9,10):
        d=data[str(k)]
        s=Seller(list(map(Q,d['a_str'])),[Q(d['x_str'])]*(k-1))
        for key in ('K_upper_lo_str','K_upper_hi_str'):
            totals=[x+y for x,y in zip(totals,check(s,Q(d[key])))]
    if min(totals)==0:raise ValueError(totals)
    print('PASS base, improved, covariance-loss',*totals)
