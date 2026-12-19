"""Exact scalar test margins on witnesses, not a stationarity check."""
from verify_adjacent import Q, ROOT, Seller, json, ordered_tree
from verify_first_rational import log_lower


def margins(s, K):
    r = 1/s.Y[0]-1
    delta = s.d/s.Y[0]
    A = sum(s.a)
    H = sum(w for v, w in ordered_tree(s))-1
    G = sum(w*s.E(v) for v, w in ordered_tree(s) if v < 1)/(s.q*s.Y[0])
    P = Q(0)
    for a, b in zip(s.a, s.a[1:]):
        P += a
        D = r+P
        L = log_lower(P/r)
        t = A-P-b
        N = K-delta/D
        p = (K-max(0,1-P)*N)/D
        z = N-max(0,(K*A*A/2-delta)/(r+A))-t*p
        tests = {'L': H+N-p+min(z*H,z*log_lower(t/(D+b)))}
        if D*P <= r*(1-P):
            if delta >= K*P*P/2:
                tests['E'] = delta/r/D+K*(D*L/P-1)-(1+H)*(1/s.q+K-(delta-K*P*P/2)/D)
            tests['M'] = (delta*(P**2/r/D**2+2*(L-P/D))
                          -K*(1+G-r*H)*(2*(P-r*L)+b*P/D))/P
        yield tests


if __name__ == '__main__':
    data = json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                      parse_float=str)['exact_verified_witnesses']
    for k in (8,9,10):
        d = data[str(k)]
        s = Seller(list(map(Q,d['a_str'])),[Q(d['x_str'])]*(k-1))
        for key in ('K_upper_lo_str','K_upper_hi_str'):
            rows = list(margins(s,Q(d[key])))
            least = min(max(row.values()) for row in rows)
            if least <= 0 or len(rows) != k-2:
                raise ValueError(k,key,rows)
            print(k,key,*(max(row,key=row.get) for row in rows),least*100//1)
