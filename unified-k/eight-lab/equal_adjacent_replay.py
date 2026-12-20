#!/usr/bin/env python3
"""Exact replay for EQUAL_ADJACENT.md; arbitrary finite rank, one core.

Run from this directory with assertions enabled:
    python3 -B -u equal_adjacent_replay.py

All proof checks use Fraction arithmetic.  Floats are used only to print
short diagnostics for fractions whose exact numerators are very large.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


class D:
    """First-order exact dual number."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=Q(0)):
        self.v = v if isinstance(v, Q) else Q(v)
        self.d = d if isinstance(d, Q) else Q(d)

    def __add__(self, other):
        other = other if isinstance(other, D) else D(other)
        return D(self.v + other.v, self.d + other.d)
    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, -self.d)

    def __sub__(self, other):
        return self + (-other if isinstance(other, D) else D(-other))

    def __rsub__(self, other):
        return D(other) + (-self)

    def __mul__(self, other):
        other = other if isinstance(other, D) else D(other)
        return D(self.v * other.v,
                 self.v * other.d + other.v * self.d)
    __rmul__ = __mul__

    def inv(self):
        v = 1 / self.v
        return D(v, -v * v * self.d)

    def __truediv__(self, other):
        return self * (other.inv() if isinstance(other, D) else D(other).inv())

    def __rtruediv__(self, other):
        return D(other) * self.inv()

    def same(self, other):
        return self.v == other.v and self.d == other.d


def dprod(items):
    out = D(1)
    for value in items:
        out = out * value
    return out


def dsum(items):
    out = D(0)
    for value in items:
        out = out + value
    return out


def hazard_duals(al, m):
    return [D(a, Q(1 if i == m else -1 if i == m + 1 else 0))
            for i, a in enumerate(al)]


def evaluate(al, r, m, want_nodes=False):
    """Evaluate the normalized diagonal tree and the transfer delta.

    al[m] must equal al[m+1].  The perturbation is
    a_m += eps, a_{m+1} -= eps.  G=sum(V), H=sum(W), V=W*D.
    """
    n = len(al)
    assert n >= 2 and 0 <= m < n - 1
    assert al[m] == al[m + 1]
    assert all(0 < a < 1 for a in al) and r > 0
    ald = hazard_duals(al, m)
    rd = D(r)
    x = 1 / (1 + rd)
    q = dprod(1 - a for a in ald)
    A = dsum(ald)
    M = 1 - q * (1 + x * A)
    G, H = D(0), D(0)
    nodes = []

    def tree(j, z, w, path):
        nonlocal G, H
        for i in range(j):
            s = 1 - z
            for u in range(i + 1, j):
                s = s * (1 - ald[u])
            zz = ald[i] * s
            prefix = dsum(ald[:i])
            denominator = rd + prefix + zz
            gain = ald[i] * (1 - s)
            V = w * gain
            W = V / denominator
            G = G + V
            H = H + W
            if want_nodes:
                nodes.append(dict(path=path + (i,), W=W, D=denominator,
                                  V=V, z=z, w=w, s=s, gain=gain))
            tree(i, zz, W, path + (i,))

    tree(n, D(1), D(1), ())
    B = 1 + M * H
    L = q * x * G
    K = B / L
    C = H + 1 / M
    R = G / C
    F = K / (1 + K)
    gate_w = (1 - ald[m]) * (1 - ald[m + 1]) / (1 + H)
    Theta = gate_w.v * (-M.v * H.d + (B.v / G.v) * G.d)

    # At equal adjacent hazards q, A, M and qx are stationary in delta.
    assert A.d == 0 and q.d == 0 and M.d == 0 and (q * x).d == 0
    assert C.d == H.d
    assert K.same(M / (q * x * R))
    assert K.d / K.v == -R.d / R.v
    assert F.d == K.d / (1 + K.v) ** 2
    assert Theta == gate_w.v * M.v * C.v ** 2 / G.v * R.d
    assert (Theta > 0) == (R.d > 0)
    assert (Theta < 0) == (R.d < 0)
    return dict(al=al, r=r, m=m, x=x, q=q, A=A, M=M, G=G, H=H,
                B=B, L=L, K=K, C=C, R=R, F=F, gate_w=gate_w,
                Theta=Theta, nodes=nodes)


def local_pair(al, r, m, j, z, w):
    """Transposed child edges from one fixed incoming state (j,z,w).

    The incoming z,w are held fixed while the two hazards move.  This is
    the conditional calculation used in EQUAL_ADJACENT.md section 3.
    """
    assert al[m] == al[m + 1] and j > m + 1 and j <= len(al)
    assert 0 <= z <= 1 and w > 0 and r > 0
    ald = hazard_duals(al, m)
    rd, zd, wd = D(r), D(z), D(w)

    def edge(i):
        s = 1 - zd
        for u in range(i + 1, j):
            s = s * (1 - ald[u])
        prefix = dsum(ald[:i])
        denominator = rd + prefix + ald[i] * s
        V = wd * ald[i] * (1 - s)
        W = V / denominator
        return dict(s=s, D=denominator, V=V, W=W)

    lower, upper = edge(m), edge(m + 1)
    a = al[m]
    T = r + sum(al[:m])
    P = Q(1)
    for u in range(m + 2, j):
        P *= 1 - al[u]
    s = P * (1 - z)
    DL = T + a * (1 - a) * s
    DU = T + a * (1 + s)
    VL = w * a * (1 - (1 - a) * s)
    VU = w * a * (1 - s)

    assert lower["s"].v == (1 - a) * s and upper["s"].v == s
    assert lower["D"].v == DL and upper["D"].v == DU
    assert lower["V"].v == VL and upper["V"].v == VU
    assert lower["W"].v == VL / DL and upper["W"].v == VU / DU
    assert lower["V"].d == w * (1 - s)
    assert upper["V"].d == -w * (1 - s)
    assert lower["D"].d == s and upper["D"].d == 1 - s
    assert lower["W"].d == w * ((1 - s) * T - a * a * s) / DL ** 2
    assert upper["W"].d == -w * (1 - s) * (T + 2 * a) / DU ** 2
    assert DU - DL == a * (1 + a * s)
    assert VL - VU == w * a * a * s
    assert lower["V"].d + upper["V"].d == 0
    assert DU > DL and VL >= VU and lower["W"].v > upper["W"].v

    if z == 1:
        assert s == 0
        assert lower["W"].d + upper["W"].d == w * a * a / (T * (T + a) ** 2)
        assert lower["W"].d + upper["W"].d > 0
    if z == 0 and j == m + 2:
        assert s == 1
        assert lower["W"].d + upper["W"].d == -w * a * a / DL ** 2
        assert lower["W"].d + upper["W"].d < 0
    return lower, upper


def replay_local_pairs():
    count = 0
    for n in range(2, 10):
        for m in range(n - 1):
            for j in range(m + 2, n + 1):
                for z in (Q(0), Q(1, 3), Q(1)):
                    al = [Q(1 + (i % 4), 10) for i in range(n)]
                    al[m] = al[m + 1] = Q(1, 5)
                    local_pair(al, Q(1, 10), m, j, z, Q(2, 3))
                    count += 1
    print(f"LOCAL PAIR PASS {count} arbitrary-rank/incoming-state cases; "
          "root pair delta-H > 0 and nonroot s=1 pair delta-H < 0", flush=True)


def transposed_path(path, m):
    labels = [m + 1 if i == m else m if i == m + 1 else i for i in path]
    return tuple(sorted(labels, reverse=True))


def check_path_classes(ev):
    m = ev["m"]
    counts = dict(below=0, above=0, jump=0, both=0, single=0)
    paths = {node["path"] for node in ev["nodes"]}
    for node in ev["nodes"]:
        path = node["path"]
        S = set(path)
        has_lower, has_upper = m in S, m + 1 in S
        if has_lower and has_upper:
            counts["both"] += 1
            continue
        if has_lower or has_upper:
            counts["single"] += 1
            assert transposed_path(path, m) in paths
            continue
        if all(i < m for i in S):
            kind = "below"
        elif all(i > m + 1 for i in S):
            kind = "above"
        else:
            kind = "jump"
        counts[kind] += 1
        assert node["W"].d == 0 and node["D"].d == 0 and node["V"].d == 0, (
            m, path, kind, node["W"].d, node["D"].d, node["V"].d)
    return counts


def replay_full_trees():
    totals = dict(below=0, above=0, jump=0, both=0, single=0)
    count = 0
    for n in range(2, 9):
        for m in range(n - 1):
            for variant in (0, 1):
                al = [Q(1 + ((i + variant) % 4), 10) for i in range(n)]
                al[m] = al[m + 1] = Q(1, 5) if variant == 0 else Q(3, 10)
                r = Q(1, 10) if variant == 0 else Q(1, 3)
                ev = evaluate(al, r, m, want_nodes=True)
                counts = check_path_classes(ev)
                for key in totals:
                    totals[key] += counts[key]
                count += 1
    print(f"FULL TREE PASS {count} exact equal-pair trees, ranks 2..8; "
          f"path classes {totals}; below/above/jump derivatives all zero",
          flush=True)


def replay_two_and_three():
    for a in (Q(1, 10), Q(1, 2), Q(9, 10)):
        for r in (Q(1, 100), Q(1, 10), Q(2)):
            ev = evaluate([a, a], r, 0)
            assert ev["G"].d == 0
            assert ev["H"].d == a * a / (r * (r + a) ** 2)
            assert ev["H"].d > 0 and ev["Theta"] < 0
    print("RANK 2 PASS delta-G=0, delta-H=a^2/(r(r+a)^2)>0, Theta<0",
          flush=True)

    for a, b, r in ((Q(1, 10), Q(1, 5), Q(1, 10)),
                    (Q(9, 10), Q(9, 10), Q(1, 10)),
                    (Q(1, 2), Q(4, 5), Q(2))):
        ev = evaluate([a, a, b], r, 0)
        R0 = r + 2 * a
        denominator = r + a * (1 - a)
        dh = (a * a / (r * (r + a) ** 2)
              - b * a * a / (R0 * denominator ** 2))
        assert ev["G"].d == 0 and ev["H"].d == dh
        assert ev["Theta"] == -ev["gate_w"].v * ev["M"].v * dh
        assert (ev["Theta"] < 0) == (R0 * denominator ** 2 > b * r * (r + a) ** 2)

    al = [Q(9, 10)] * 3
    r = Q(1, 10)
    ev = evaluate(al, r, 0)
    assert ev["q"].v == Q(1, 1000) and ev["x"].v == Q(10, 11)
    assert ev["M"].v == Q(5481, 5500)
    assert ev["G"].v == Q(5859, 1900) and ev["G"].d == 0
    assert ev["H"].v == Q(44739, 3610)
    assert ev["H"].d == Q(-173421, 68590)
    assert ev["B"].v == Q(265069459, 19855000)
    assert ev["gate_w"].v == Q(361, 483490)
    assert ev["Theta"] == Q(135788643, 72178150000) and ev["Theta"] > 0
    print("RANK 3 EXACT C1 COUNTEREXAMPLE al=[9/10,9/10,9/10], "
          "r=1/10, m=0", flush=True)
    print(f"  delta-G={ev['G'].d}; delta-H={ev['H'].d}; "
          f"Theta={ev['Theta']} > 0", flush=True)


def replay_four_and_seven():
    al = [Q(1, 10), Q(9, 10), Q(9, 10), Q(4, 5)]
    r = Q(1, 5)
    ev = evaluate(al, r, 1)
    assert ev["G"].v == Q(113601, 36400)
    assert ev["G"].d == Q(873, 189280) and ev["G"].d > 0
    assert ev["H"].v == Q(1509536, 253461)
    assert ev["H"].d == Q(-15888255, 311663716) and ev["H"].d < 0
    assert ev["M"].v == Q(19883, 20000)
    assert ev["B"].v == Q(1096353884, 158413125)
    assert ev["gate_w"].v == Q(253461, 176299700)
    assert ev["Theta"] == Q(2339831389400997, 26720628494100800000)
    assert ev["Theta"] > 0
    print("RANK 4 INTERIOR-PAIR EXACT C1/C1a' COUNTEREXAMPLE "
          "al=[1/10,9/10,9/10,4/5], r=1/5, m=1", flush=True)
    print(f"  delta-G={ev['G'].d} > 0; delta-H={ev['H'].d} < 0; "
          f"Theta={ev['Theta']} > 0", flush=True)

    # Same node count as ADJACENT_GATE, but deliberately outside D'.
    al = [Q(9, 10)] * 7
    ev = evaluate(al, Q(1, 10), 0)
    assert ev["G"].d < 0 and ev["H"].d < 0 and ev["Theta"] > 0
    print("RANK 7 OUT-OF-D' EXACT SIGN PASS al=[9/10]*7, r=1/10, m=0 "
          "(exact fraction omitted only for readability)", flush=True)
    print(f"  delta-G={float(ev['G'].d):+.12e}; "
          f"delta-H={float(ev['H'].d):+.12e}; "
          f"Theta={float(ev['Theta']):+.12e} > 0", flush=True)


def cross_check_adjacent_gate(al, r, m):
    import adjacent_gate
    ev = evaluate(al, r, m)
    res = adjacent_gate.residuals(al, 1 / (1 + r), m)
    base = res["base"]
    assert ev["G"].v == base["G"].v and ev["H"].v == base["H"].v
    assert ev["G"].d == res["dG"] and ev["H"].d == res["dH"]
    assert ev["Theta"] == res["Theta"]
    assert ev["M"].v == base["M"].v and ev["B"].v == base["B"].v


def replay_domain_controls():
    bases = [
        [Q(1, 20), Q(3, 50), Q(7, 100), Q(2, 25),
         Q(9, 100), Q(1, 10), Q(11, 100)],
        [Q(1, 100), Q(1, 20), Q(1, 10), Q(1, 10),
         Q(1, 10), Q(1, 10), Q(1, 10)],
        [Q(2, 25)] * 7,
    ]
    import adjacent_gate
    count = 0
    for base in bases:
        assert sum(base) == Q(14, 25)
        for m in range(6):
            al = list(base)
            al[m] = al[m + 1] = (al[m] + al[m + 1]) / 2
            assert sum(al) == sum(base)
            for r in (Q(1, 50), Q(1, 10), Q(15, 64)):
                assert (adjacent_gate.A_LO < sum(al) < adjacent_gate.A_HI
                        and adjacent_gate.R_LO < r <= adjacent_gate.R_HI
                        and all(adjacent_gate.A_FLOOR < a < adjacent_gate.A_CAP
                                for a in al))
                ev = evaluate(al, r, m)
                assert ev["G"].d < 0 < ev["H"].d and ev["Theta"] < 0
                cross_check_adjacent_gate(al, r, m)
                count += 1
    print(f"ORIGINAL D' CONTROL PASS {count} deterministic exact points; "
          "delta-G<0<delta-H and Theta<0, cross-checked against adjacent_gate "
          "(finite pilot, not a coverage proof)", flush=True)


def main():
    replay_local_pairs()
    replay_full_trees()
    replay_two_and_three()
    replay_four_and_seven()
    replay_domain_controls()
    print("EQUAL ADJACENT REPLAY OK: arbitrary-rank counterexamples are exact; "
          "the original seven-hazard D' conjecture remains open", flush=True)


if __name__ == "__main__":
    main()
