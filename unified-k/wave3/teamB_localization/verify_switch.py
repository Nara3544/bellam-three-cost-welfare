"""Check the switch identity against forward differentiation, including ties."""
from verify_endpoint import Q, ROOT, Seller, json, eval_raw_ordered
from verify_unified import Dual


def differentiate(s,K,j):
    P = [Dual(1)]
    for i,a in enumerate(s.a,1):
        P.append(P[-1]*(1-Dual(a,1-a if i==j else 0)))
    F = [P[-1]/p for p in P]
    f = [F[0]]+[y-x for x,y in zip(F,F[1:])]
    c = [Dual(0)]+[1-p*y for p,y in zip(P[1:],s.Y)]
    M = sum(h*z for h,z in zip(f,c))
    def visit(v,end):
        sh = Dual(0)
        for i in range(1,end):
            gap = v-c[i]
            sh += f[i]*gap*visit(c[i]-gap*f[i]/F[i-1],i)
        if end==s.k:
            return sh
        return K+(sh-M)/sum(f[i]*(v-c[i]) for i in range(end))
    return visit(Dual(1),s.k).dv


def sources(s,K):
    result = [Q(0)]*s.k
    def visit(v,end,w):
        E = s.E(v)
        sh = derivative = Q(0)
        B = []
        for i in range(1,end):
            gap = v-s.c[i]
            u = s.c[i]-s.rho[i-1]*gap
            n,dn = visit(u,i,w*s.f[i]*gap/s.E(u))
            B.append(s.F[i-1]*gap*n-s.f[i]*gap**2*dn/(1-s.a[i-1])-sh)
            sh += s.f[i]*gap*n
            derivative += s.f[i]*(n-gap*s.rho[i-1]*dn)
        n = K+(sh-s.M)/E
        for j in range(2,s.k):
            C = s.E(s.c[j])
            if end==s.k:
                term = B[j-1]
            elif v<=s.c[j]:
                term = -s.M-C
            else:
                term = B[j-1]-C*(K+1-n)
            result[j] += w*term
        return n, ((K-n)*s.F[end-1]+derivative)/E
    visit(Q(1),s.k,Q(1))
    return result


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    data=json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                    parse_float=str)['exact_verified_witnesses']
    for k in range(3,11):
        if k<8:
            a=[Q(i+1,10*k) for i in range(1,k)]
            x=Q(4,5)
            K=Q(5)
        else:
            row=data[str(k)]
            a=list(map(Q,row['a_str']))
            x=Q(row['x_str'])
            K=Q(row['K_upper_lo_str'])
        s=Seller(a,[x]*(k-1))
        vals=sources(s,K)
        suffix=eval_raw_ordered(s,K)[3]
        for j in range(2,k):
            assert vals[j]==suffix[j-2]+differentiate(s,K,j)
        print(k,'PASS',k-2,'switches')
