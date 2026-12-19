from verify_endpoint import Q, ROOT, Seller, json, eval_raw_ordered, jet
from verify_first import ordered_tree

def bounds(s,K):
    x=s.Y[0]
    tree=ordered_tree(s)
    J=eval_raw_ordered(s,K)[1]
    for j in range(1,s.k-1):
        a,b=s.a[j-1:j+1]
        D=s.E(s.c[j])/(s.q*x)
        p=jet(s,K,s.c[j])[1]*s.P[j-1]*x
        low=Q(0)
        for v,w in tree:
            if v<s.c[j+1]: continue
            l=(v-s.c[j])/(1-s.c[j])
            m=(v-s.c[j+1])/(1-s.c[j+1])
            z=D-a*l
            low+=w*((a*l*D/z+l*(D/z)**2-m*(1-a))*p-m*K*(a/D+b/(D+b*(1-m))))
        assert low<=J[j]-J[j-1]
        yield j, J[j-1],J[j],low

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    data=json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                    parse_float=str)['exact_verified_witnesses']
    for k in (8,9,10):
        d=data[str(k)]
        s=Seller(list(map(Q,d['a_str'])),[Q(d['x_str'])]*(k-1))
        for key in ('K_upper_lo_str','K_upper_hi_str'):
            P=Q(0)
            total=Q(0)
            margins=[]
            for j,x,y,b in bounds(s,Q(d[key])):
                P+=s.a[j-1]
                total+=P*b
                margins.append(total/P)
            assert min(margins)>0
            print(k,key,'minimum prefix margin x100 rounded down',min(margins)*100//1)
