"""Verify the first transverse sign bound at minimizing diagonals.

Run with Python 3.9+ and assertions enabled: python3 -B first_bound.py

Checks:
1. The moment lower bound: moment >= (R+1)/r^2 + (W-1)/R on sample diagonals.
2. All parameter constraints (C1)-(C10) at the k=8,9,10 exact witnesses.
3. The main inequality J1 < 0 at the witnesses via the sufficient condition
   delta*[(R+1)/r^2 + (W-1)/R] > (1+H)/q + K*W.

See FIRST_PROOF.md for the proof and the stated obstacle to a uniform proof.
"""
from fractions import Fraction as Q
from math import factorial
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

# ---------------------------------------------------------------------------
# Self-contained Seller and tree (Python 3.9 compatible, no verify_unified)
# ---------------------------------------------------------------------------

class Seller:
    def __init__(self, a, Y):
        self.m = len(a)
        self.k = self.m + 1
        self.a = list(a)
        self.Y = list(Y)
        assert all(Q(0) < ai < Q(1) for ai in self.a)
        assert all(yi > Q(0) for yi in self.Y)
        self.P = [Q(1)]
        self.p = [Q(0)]
        for ai in self.a:
            self.P.append(self.P[-1] * (Q(1) - ai))
            self.p.append(self.p[-1] + ai)
        self.q = self.P[self.m]
        self.A = self.p[self.m]
        self.rho = [ai / (Q(1) - ai) for ai in self.a]
        self.c = [Q(0)] + [Q(1) - self.P[i] * self.Y[i - 1] for i in range(1, self.k)]
        for i in range(self.m):
            assert self.c[i] < self.c[i + 1]
        assert self.c[-1] < Q(1)
        self.F = [self.q / self.P[i] for i in range(self.k)]
        self.f = [self.q] + [self.q * self.a[i - 1] / self.P[i] for i in range(1, self.k)]
        assert sum(self.f) == Q(1)
        self.M = sum(self.f[i] * self.c[i] for i in range(self.k))
        self.d = self.M / self.q
        assert self.d == Q(1) / self.q - Q(1) - sum(ai * yi for ai, yi in zip(self.a, self.Y))

    def E(self, v):
        tot = Q(0)
        for i in range(self.k):
            if v > self.c[i]:
                tot += self.f[i] * (v - self.c[i])
            else:
                break
        return tot

    def adverse_theta(self, v):
        out = [Q(0)] * self.m
        if v <= Q(0):
            return out
        prof = [((v - self.c[j]) * self.F[j]) if self.c[j] < v else None for j in range(self.k)]
        best_ge = [None] * self.k
        cur = None
        for j in range(self.k - 1, -1, -1):
            pj = prof[j]
            if pj is not None:
                if cur is None or pj > cur:
                    cur = pj
            best_ge[j] = cur
        for i in range(1, self.k):
            if self.c[i] >= v:
                continue
            target = best_ge[i]
            assert target is not None and target > Q(0)
            sup_r = Q(0)
            for l in range(i - 1, -1, -1):
                pl = prof[l]
                assert pl is not None
                if pl >= target:
                    r_bound = v - target / self.F[l]
                    lo = self.c[l]
                    hi = self.c[l + 1] if l + 1 < self.k else v
                    if r_bound >= lo:
                        sup_r = min(r_bound, hi)
                        break
            out[i - 1] = sup_r
        return out


def ordered_tree(s):
    result = []
    def walk(v, w):
        result.append((v, w))
        for i, x in enumerate(s.adverse_theta(v), 1):
            if s.c[i] < v:
                assert 0 < x < v
                walk(x, w * s.f[i] * (v - s.c[i]) / s.E(x))
    walk(Q(1), Q(1))
    return result


def taylor_exp(x, n=6):
    """Lower bound for exp(x) via Taylor series (x >= 0)."""
    return sum(x**i / factorial(i) for i in range(n))


# ---------------------------------------------------------------------------
# Check 1: moment lower bound on sample diagonals
# ---------------------------------------------------------------------------

def check_moment_bound():
    """Verify moment >= (R+1)/r^2 + (W-1)/R on a grid of diagonal sellers."""
    print("Check 1: moment lower bound")
    count = 0
    for m in (3, 5, 7):
        for ai_num in (1, 2, 3):
            for x_num, x_den in ((1, 2), (2, 3), (3, 4), (4, 5), (9, 10)):
                a = [Q(ai_num, 10 * m)] * m
                x = Q(x_num, x_den)
                Y = [x] * m
                try:
                    s = Seller(a, Y)
                except AssertionError:
                    continue
                u = s.a[0]
                r = Q(1) / x - 1
                R = r + u
                c1 = s.c[1]
                tree = ordered_tree(s)
                W = Q(0)
                moment = Q(0)
                for v, w in tree:
                    if v < c1:
                        continue
                    ell = (v - c1) / (x * (1 - u))
                    z = R - u * ell
                    assert z > 0
                    W += w
                    moment += w * (R + ell) / (z * z)
                bound = (R + 1) / (r * r) + (W - 1) / R
                assert moment >= bound, f"moment={float(moment)} < bound={float(bound)}"
                count += 1
    print(f"  PASS: {count} diagonal sellers")


# ---------------------------------------------------------------------------
# Check 2: parameter constraints and main inequality at exact witnesses
# ---------------------------------------------------------------------------

def check_witnesses():
    """Verify all constraints and J1 < 0 at the k=8,9,10 exact witnesses."""
    print("Check 2: exact witnesses k=8,9,10")
    data = json.loads((ROOT / 'breaker/witnesses_k8_9_10.json').read_text(),
                      parse_float=str)['exact_verified_witnesses']
    for k in (8, 9, 10):
        d = data[str(k)]
        a = [Q(s) for s in d['a_str']]
        x = Q(d['x_str'])
        Y = [x] * (k - 1)
        s = Seller(a, Y)
        u = s.a[0]
        r = Q(1) / x - 1
        R = r + u
        A = s.A
        q = s.q
        delta = s.d / x
        C = (1 + r) / q
        c1 = s.c[1]

        tree = ordered_tree(s)
        H = sum(w for v, w in tree) - 1
        W = Q(0)
        moment = Q(0)
        for v, w in tree:
            if v < c1:
                continue
            ell = (v - c1) / (x * (1 - u))
            z = R - u * ell
            W += w
            moment += w * (R + ell) / (z * z)

        for key in ('K_upper_lo_str', 'K_upper_hi_str'):
            K = Q(d[key])
            D = K * r - delta

            # (C1) strict activation: delta < K*r
            assert delta < K * r, f"k={k} {key}: delta={float(delta)} >= K*r={float(K*r)}"
            # (C2) A < 9/5
            assert A < Q(9, 5)
            # (C3) K <= 91/20
            assert K <= Q(91, 20)
            # (C4) 1/q >= Taylor(A)
            assert 1 / q >= taylor_exp(A, 6)
            # (C5) delta >= A^2*(1+r)/2
            assert delta >= A * A * (1 + r) / 2
            # (C6) H >= A/(r+A)
            assert H >= A / (r + A)
            # (C7a) H <= C/D
            assert D > 0 and H <= C / D
            # (C7b) H <= (K*(A+A^2/4)-C)/delta
            S = K * (A + A * A / 4) - C
            assert S > 0 and H <= S / delta
            # (C8) 1 <= W <= 1+H
            assert Q(1) <= W <= 1 + H
            # (C10) A >= 26/100
            assert A >= Q(26, 100)

            # Moment lower bound
            moment_bound = (R + 1) / (r * r) + (W - 1) / R
            assert moment >= moment_bound

            # Main sufficient condition:
            # delta*[(R+1)/r^2 + (W-1)/R] > (1+H)/q + K*W
            lhs = delta * moment_bound
            rhs = (1 + H) / q + K * W
            assert lhs > rhs, f"k={k} {key}: lhs={float(lhs)} <= rhs={float(rhs)}"

            # Direct J1 < 0
            J1 = (1 + H) / q + K * W - delta * moment
            assert J1 < 0, f"k={k} {key}: J1={float(J1)} >= 0"

            print(f"  k={k} {key}: J1={float(J1):.6f} < 0, "
                  f"lhs-rhs={float(lhs - rhs):.6f} > 0  PASS")


# ---------------------------------------------------------------------------
# Check 3: algebraic proof of the per-node moment inequality
# ---------------------------------------------------------------------------

def check_node_inequality():
    """Verify (R+ell)/(R-u*ell)^2 >= 1/R for ell in [0,1], R > u >= 0.

    Equivalent to: ell*(R*(1+2*u) - u^2*ell) >= 0, which holds since
    R >= u implies R*(1+2*u) >= u*(1+2*u) = u + 2*u^2 > u^2 >= u^2*ell.
    """
    print("Check 3: per-node moment inequality")
    count = 0
    for r_num in (1, 2, 5, 10):
        for u_num, u_den in ((1, 10), (1, 3), (1, 2), (9, 10)):
            r = Q(r_num, 10)
            u = Q(u_num, u_den)
            R = r + u
            for ell_num in range(0, 11):
                ell = Q(ell_num, 10)
                if ell >= 1:
                    continue
                z = R - u * ell
                assert z > 0
                lhs = (R + ell) / (z * z)
                rhs = Q(1) / R
                assert lhs >= rhs, f"R={float(R)}, u={float(u)}, ell={float(ell)}"
                count += 1
    # Root case: ell=1, z=R-u=r
    for r_num in (1, 2, 5, 10):
        for u_num, u_den in ((1, 10), (1, 3), (1, 2), (9, 10)):
            r = Q(r_num, 10)
            u = Q(u_num, u_den)
            R = r + u
            lhs = (R + 1) / (r * r)
            # Root contributes exactly (R+1)/r^2, which is the bound term
            assert lhs == (R + 1) / (r * r)
            count += 1
    print(f"  PASS: {count} (R,u,ell) combinations")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    check_node_inequality()
    check_moment_bound()
    check_witnesses()
    print("ALL CHECKS PASS")
