#!/usr/bin/env python3
"""Exact checks for the signed mean-preserving tangent variation.

Run with assertions enabled and without bytecode:
    python3 -B verify_mean_tangent.py

Parts A-C are exact algebra regressions on synthetic frozen trees (not
claimed physical extremizers).  Part D is an exact rational canonical
example computed with the read-only import of unified-k/breaker/canonical_k.py.
"""
from fractions import Fraction as F
from bisect import bisect_right
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Exact dual numbers
# ---------------------------------------------------------------------------

class Dual:
    def __init__(self, value, derivative=F(0)):
        self.v = F(value)
        self.d = F(derivative)

    def __add__(self, other):
        other = as_dual(other)
        return Dual(self.v + other.v, self.d + other.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, other):
        return self + (-as_dual(other))

    def __rsub__(self, other):
        return as_dual(other) + (-self)

    def __mul__(self, other):
        other = as_dual(other)
        return Dual(self.v * other.v, self.d * other.v + self.v * other.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_dual(other)
        return Dual(
            self.v / other.v,
            (self.d * other.v - self.v * other.d) / (other.v * other.v),
        )

    def __rtruediv__(self, other):
        return as_dual(other) / self


def as_dual(x):
    return x if isinstance(x, Dual) else Dual(x)


def positive(x):
    """Positive part with the branch fixed at the original point."""
    x = as_dual(x)
    return Dual(max(F(0), x.v), x.d if x.v > 0 else F(0))


# ---------------------------------------------------------------------------
# Part A: general signed mass-perturbation evaluator on a frozen tree
# ---------------------------------------------------------------------------

def evaluate_tree_signed(c, f, tree, K, rates):
    """Frozen-tree score and its exact derivative under signed mass rates.

    rates[i] = d f_i / d eps for i = 0..m (arbitrary signs, rank 0 included).
    The tree (nodes, parents, edge ranks) is frozen; masses, gains, weights
    and scores are recomputed in dual arithmetic.  Returns the total dual
    derivative of the root score together with the adjoint (local-source)
    computation with weights and scores frozen at eps = 0:

        dS/deps = root_direct + sum_{v != root} w_v * [
            (K - n_v) * dE(v) - dM + sum_l r_l (v - c_l)^+ n_{l,v} ]

    with dE(v) = sum_l r_l (v - c_l)^+, dM = sum_l r_l c_l, and
    root_direct = sum_{root edges i} r_i (1 - c_i)^+ n_{i,root}.
    """
    m = len(c) - 1
    n_nodes = len(tree)
    assert len(rates) == m + 1
    masses = [Dual(f[i], rates[i]) for i in range(m + 1)]

    def E(v):
        return sum((masses[i] * positive(v - c[i]) for i in range(m + 1)), Dual(0))

    mean = sum((masses[i] * c[i] for i in range(m + 1)), Dual(0))
    values = [Dual(row["v"]) for row in tree]
    children = [[] for _ in range(n_nodes)]
    for i in range(1, n_nodes):
        children[tree[i]["p"]].append(i)

    gains = [None] * n_nodes
    weights = [None] * n_nodes
    scores = [None] * n_nodes
    for i in range(1, n_nodes):
        parent = tree[i]["p"]
        rank = tree[i]["r"]
        gains[i] = masses[rank] * positive(values[parent] - c[rank])
    weights[0] = Dual(1)
    for i in range(1, n_nodes):
        weights[i] = weights[tree[i]["p"]] * gains[i] / E(values[i])
    for i in range(n_nodes - 1, 0, -1):
        scores[i] = (
            K * E(values[i])
            - mean
            + sum((gains[j] * scores[j] for j in children[i]), Dual(0))
        ) / E(values[i])
    root_score = sum((gains[j] * scores[j] for j in children[0]), Dual(0))

    # Adjoint formula with value parts (frozen weights/scores).
    dE = lambda v: sum((rates[l] * max(F(0), v - c[l]) for l in range(m + 1)), F(0))
    dM = sum((rates[l] * c[l] for l in range(m + 1)), F(0))
    adjoint = F(0)
    # root direct term
    for j in children[0]:
        rank = tree[j]["r"]
        adjoint += rates[rank] * max(F(0), values[0].v - c[rank]) * scores[j].v
    # nonroot local sources
    for i in range(1, n_nodes):
        v = values[i].v
        bracket = (K - scores[i].v) * dE(v) - dM
        for j in children[i]:
            rank = tree[j]["r"]
            bracket += rates[rank] * max(F(0), v - c[rank]) * scores[j].v
        adjoint += weights[i].v * bracket

    return {
        "root_derivative": root_score.d,
        "adjoint_derivative": adjoint,
        "c": c,
        "f": f,
        "tree": tree,
        "K": K,
        "rates": rates,
        "children": children,
        "values": values,
        "weights": weights,
        "scores": scores,
        "masses": masses,
        "E": E,
        "mean": mean,
    }


def random_tree(rng, c):
    m = len(c) - 1
    n_nodes = rng.randint(2, 10)
    tree = [{"v": F(1)}]
    for i in range(1, n_nodes):
        parent = rng.randrange(i)
        parent_value = tree[parent]["v"]
        eligible = [r for r in range(1, m + 1) if c[r] < parent_value]
        if not eligible:
            parent = 0
            parent_value = tree[parent]["v"]
            eligible = [r for r in range(1, m + 1) if c[r] < parent_value]
        rank = rng.choice(eligible)
        while True:
            value = parent_value * F(rng.randint(1, 9), 10)
            if value > 0 and value not in c:
                break
        tree.append({"p": parent, "r": rank, "v": value})
    return tree


def tangent_rates(c, f, ell, variant, rng):
    """Signed mean-preserving tangent rates on the inactive prefix 1..ell.

    variant "A": zero atom free; constraints sum_{j=1..ell} r_j c_j = 0 and
    r_0 = -sum_{j=1..ell} r_j (prefix mass F preserved).
    variant "B": zero atom fixed; constraints sum_{j=1..ell} r_j = 0 and
    sum_{j=1..ell} r_j c_j = 0.
    Returns rates[0..m] with rates[l] = 0 for l > ell.
    """
    m = len(c) - 1
    rates = [F(0)] * (m + 1)
    if variant == "A":
        # random r_1..r_ell projected onto sum r_j c_j = 0
        raw = [F(rng.randint(-5, 5), 7) for _ in range(ell)]
        # project: subtract (sum raw_j c_j / sum c_j^2) * c_j
        num = sum((raw[j] * c[j + 1] for j in range(ell)), F(0))
        den = sum((c[j + 1] ** 2 for j in range(ell)), F(0))
        if den == 0:
            return rates
        coef = num / den
        r = [raw[j] - coef * c[j + 1] for j in range(ell)]
        for j in range(ell):
            rates[j + 1] = r[j]
        rates[0] = -sum(r, F(0))
    else:
        # random r_1..r_ell projected onto sum r_j = 0 and sum r_j c_j = 0
        raw = [F(rng.randint(-5, 5), 7) for _ in range(ell)]
        s0 = sum(raw, F(0))
        s1 = sum((raw[j] * c[j + 1] for j in range(ell)), F(0))
        # solve for corrections a (constant) and b (proportional to c):
        # sum (raw_j - a - b c_j) = 0, sum (raw_j - a - b c_j) c_j = 0
        n = F(ell)
        sc = sum((c[j + 1] for j in range(ell)), F(0))
        sc2 = sum((c[j + 1] ** 2 for j in range(ell)), F(0))
        # [n, sc; sc, sc2] [a; b] = [s0; s1]
        det = n * sc2 - sc * sc
        if det == 0:
            return rates
        a = (s0 * sc2 - s1 * sc) / det
        b = (n * s1 - sc * s0) / det
        r = [raw[j] - a - b * c[j + 1] for j in range(ell)]
        for j in range(ell):
            rates[j + 1] = r[j]
        rates[0] = F(0)
    return rates


def check_signed_tree_identities():
    rng = Random(20261219)
    identity_count = 0
    tangent_count = 0
    relation_count = 0
    for _ in range(400):
        m = rng.randint(2, 5)
        costs = sorted(rng.sample(range(1, 30), m))
        c = [F(0)] + [F(x, 30) for x in costs]
        mass = [rng.randint(1, 10) for _ in range(m + 1)]
        total = sum(mass)
        f = [F(x, total) for x in mass]
        tree = random_tree(rng, c)
        K = F(9, 2)
        # arbitrary signed rates on all ranks including rank 0
        rates = [F(rng.randint(-4, 4), 7) for _ in range(m + 1)]
        result = evaluate_tree_signed(c, f, tree, K, rates)
        assert result["root_derivative"] == result["adjoint_derivative"]
        identity_count += 1

        # linearity in the rates
        basis_sum = F(0)
        for j in range(m + 1):
            basis = [F(0)] * (m + 1)
            basis[j] = F(1)
            bres = evaluate_tree_signed(c, f, tree, K, basis)
            assert bres["root_derivative"] == bres["adjoint_derivative"]
            basis_sum += rates[j] * bres["root_derivative"]
        assert result["root_derivative"] == basis_sum

        # tangent specialization, both variants
        ell = rng.randint(2, m)
        for variant in ("A", "B"):
            trates = tangent_rates(c, f, ell, variant, rng)
            if all(x == 0 for x in trates):
                continue
            # constraint checks
            assert sum(trates, F(0)) == 0  # total mass preserved
            assert sum((trates[j] * c[j] for j in range(m + 1)), F(0)) == 0  # mean preserved
            if variant == "B":
                assert sum((trates[j] for j in range(1, ell + 1)), F(0)) == 0
            tres = evaluate_tree_signed(c, f, tree, K, trates)
            assert tres["root_derivative"] == tres["adjoint_derivative"]
            # dM = 0 and dE(v) = -sum_{j=1..ell} r_j min(v, c_j) at every node
            assert tres["mean"].d == 0
            for i in range(n_nodes := len(tree)):
                v = tres["values"][i].v
                expect = -sum(
                    (trates[j] * min(v, c[j]) for j in range(1, ell + 1)), F(0)
                )
                assert tres["E"](tres["values"][i]).d == expect
            # D(r) = root_direct + sum_{j=1..ell} r_j T_j with
            # T_j = sum_{v!=root} w_v [(v-c_j)^+ n_{j,v} - (K-n_v) min(v,c_j)]
            children = tres["children"]
            values = tres["values"]
            weights = tres["weights"]
            scores = tres["scores"]
            root_direct = F(0)
            for j in children[0]:
                rank = tree[j]["r"]
                if rank <= ell:
                    root_direct += (
                        trates[rank] * max(F(0), values[0].v - c[rank]) * scores[j].v
                    )
            T = []
            for j in range(1, ell + 1):
                acc = F(0)
                for i in range(1, len(tree)):
                    v = values[i].v
                    child_gain_score = F(0)
                    for ch in children[i]:
                        if tree[ch]["r"] == j:
                            child_gain_score += max(F(0), v - c[j]) * scores[ch].v
                    acc += weights[i].v * (
                        child_gain_score - (K - scores[i].v) * min(v, c[j])
                    )
                T.append(acc)
            predicted = root_direct + sum(
                (trates[j] * T[j - 1] for j in range(1, ell + 1)), F(0)
            )
            assert tres["root_derivative"] == predicted
            tangent_count += 1

            # relation T_j = c_j * H - D_j^UV (nonroot UV coefficient), with
            # H = total nonroot weight and D_j^UV the uniform-variation
            # per-unit bracket summed over nonroot nodes.
            H = sum((weights[i].v for i in range(1, len(tree))), F(0))
            for j in range(1, ell + 1):
                Duv = F(0)
                for i in range(1, len(tree)):
                    v = values[i].v
                    child_gain_score = F(0)
                    for ch in children[i]:
                        if tree[ch]["r"] == j:
                            child_gain_score += max(F(0), v - c[j]) * scores[ch].v
                    Duv += weights[i].v * (
                        c[j]
                        + (K - scores[i].v) * min(v, c[j])
                        - child_gain_score
                    )
                assert T[j - 1] == c[j] * H - Duv
                relation_count += 1
    print("PASS exact signed-rate dual tree identities", identity_count)
    print("PASS exact tangent specialization (dM=0, dE formula, D(r)=root+sum r_j T_j)", tangent_count)
    print("PASS exact relation T_j = c_j H - D_j^UV", relation_count)


# ---------------------------------------------------------------------------
# Part C: stationarity algebra on the tangent space
# ---------------------------------------------------------------------------

def check_stationarity_algebra():
    rng = Random(777)
    countA = 0
    countB = 0
    for _ in range(300):
        ell = rng.randint(2, 6)
        costs = sorted(rng.sample(range(1, 40), ell))
        c = [F(0)] + [F(x, 40) for x in costs]
        T = [F(rng.randint(-9, 9), 5) for _ in range(ell)]
        # variant A: D(r) = sum r_j T_j = 0 for all r with sum r_j c_j = 0
        # iff T_j / c_j is constant on 1..ell.
        ratios = [T[j] / c[j + 1] for j in range(ell)]
        constant = all(x == ratios[0] for x in ratios)
        # basis directions r = c_j e_i - c_i e_j
        vanishes_all = True
        for i in range(ell):
            for j in range(i + 1, ell):
                d = c[j + 1] * T[i] - c[i + 1] * T[j]
                if d != 0:
                    vanishes_all = False
        assert vanishes_all == constant
        if constant:
            countA += 1
        # variant B: also sum r_j = 0; D = 0 on the codim-2 space iff
        # T_j = alpha + beta c_j (affine in c).
        # check via three-rank directions and the 2x2 solve
        affine = False
        if ell >= 2:
            # solve T_1 = a + b c_1, T_2 = a + b c_2
            det = c[1] - c[2]
            if det != 0:
                b = (T[0] - T[1]) / det
                a = T[0] - b * c[1]
                affine = all(T[j] == a + b * c[j + 1] for j in range(ell))
        vanishes_all_B = True
        # random tangent directions of variant B
        for _ in range(5):
            raw = [F(rng.randint(-5, 5), 7) for _ in range(ell)]
            s0 = sum(raw, F(0))
            s1 = sum((raw[j] * c[j + 1] for j in range(ell)), F(0))
            n = F(ell)
            sc = sum((c[j + 1] for j in range(ell)), F(0))
            sc2 = sum((c[j + 1] ** 2 for j in range(ell)), F(0))
            det = n * sc2 - sc * sc
            if det == 0:
                continue
            aa = (s0 * sc2 - s1 * sc) / det
            bb = (n * s1 - sc * s0) / det
            r = [raw[j] - aa - bb * c[j + 1] for j in range(ell)]
            d = sum((r[j] * T[j] for j in range(ell)), F(0))
            if d != 0:
                vanishes_all_B = False
        assert vanishes_all_B == affine
        if affine:
            countB += 1
    print("PASS stationarity algebra variant A (T proportional to c)", countA)
    print("PASS stationarity algebra variant B (T affine in c)", countB)


# ---------------------------------------------------------------------------
# Part D: exact canonical tie obstruction (frozen-selection mirror vs engine)
# ---------------------------------------------------------------------------

class FrozenMirror:
    """Frozen-selection canonical score evaluator (monotone fast path).

    Records every selection decision (segment, subinterval (m_i, r_i)
    cutoffs, sup-argmax winners, positive-part branches) at eps = 0 with
    exact Fractions, then replays the frozen structure under arbitrary
    mass perturbations (Fractions for value replays, Duals for the exact
    derivative at eps = 0).
    """

    def __init__(self, seller, K):
        self.s = seller
        self.K = F(K)
        self.c = list(seller.c)
        self.k = seller.k
        self.dec = {}
        f0 = [F(x) for x in seller.f]
        F0 = [F(x) for x in seller.F]
        M0 = F(seller.M)
        th = seller.theta_at(F(1))
        self.score_dec = []
        for idx, (t_i, m_i, r_i) in enumerate(th):
            i = idx + 1
            active = (r_i >= 0) and (t_i > 0)
            self.score_dec.append((i, m_i, r_i, active))
            if active:
                self._rec_n(("t", i), t_i, f0, F0, M0)

    def _rec_n(self, path, v0, f0, F0, M0):
        c = self.c
        K = self.K
        if v0 <= 0:
            self.dec[path] = ("zero",)
            return F(0)
        if v0 <= c[1]:
            val = K - M0 / (f0[0] * v0)
            self.dec[path] = ("seg1", val > 0)
            return val if val > 0 else F(0)
        j = bisect_right(c, v0)
        if c[j - 1] == v0:
            j -= 1
        base = self._rec_n(path + ("b",), c[j - 1], f0, F0, M0)
        terms = []
        for (uL, uR, mr) in self.s.subintervals(j):
            if uL >= v0:
                break
            terms.append(("arg", mr) if v0 <= uR else ("fixed", uR, mr))
        cands = [base]
        for ti, term in enumerate(terms):
            e = v0 if term[0] == "arg" else term[1]
            mr = term[1] if term[0] == "arg" else term[2]
            cands.append(self._rec_psi(path + ("s", ti), e, mr, j, f0, F0, M0))
        best = 0
        for idx in range(1, len(cands)):
            if cands[idx] > cands[best]:
                best = idx
        self.dec[path] = ("seg", j, terms, best)
        return cands[best]

    def _rec_psi(self, path, e0, mr, j, f0, F0, M0):
        c = self.c
        K = self.K
        num = -M0
        children = []
        for idx, (m_i, r_i) in enumerate(mr):
            i = idx + 1
            if r_i < 0:
                continue
            t0 = e0 - (e0 - c[m_i]) * F0[m_i] / F0[r_i]
            if t0 <= 0:
                continue
            children.append((i, m_i, r_i))
            num += f0[i] * (e0 - c[i]) * self._rec_n(path + (i,), t0, f0, F0, M0)
        E0 = sum(f0[l] * max(F(0), e0 - c[l]) for l in range(self.k))
        self.dec[path] = ("psi", j, children)
        return K + num / E0

    def score(self, masses):
        tot = None
        for (i, m_i, r_i, active) in self.score_dec:
            if not active:
                continue
            Fm = sum(masses[l] for l in range(m_i + 1))
            Fr = sum(masses[l] for l in range(r_i + 1))
            t = 1 - (1 - self.c[m_i]) * Fm / Fr
            term = masses[i] * (1 - self.c[i]) * self._n(("t", i), t, masses)
            tot = term if tot is None else tot + term
        return tot if tot is not None else F(0)

    def _n(self, path, v, masses):
        rec = self.dec[path]
        kind = rec[0]
        z = Dual(0) if isinstance(v, Dual) else F(0)
        if kind == "zero":
            return z
        if kind == "seg1":
            M = sum(masses[l] * self.c[l] for l in range(self.k))
            val = self.K - M / (masses[0] * v)
            return val if rec[1] else z
        _, j, terms, best = rec
        cands = [self._n(path + ("b",), self.c[j - 1], masses)]
        for ti, term in enumerate(terms):
            e = v if term[0] == "arg" else term[1]
            mr = term[1] if term[0] == "arg" else term[2]
            cands.append(self._psi(path + ("s", ti), e, mr, j, masses))
        return cands[best]

    def _psi(self, path, e, mr, j, masses):
        children = self.dec[path][2]
        M = sum(masses[l] * self.c[l] for l in range(self.k))
        num = -M
        for (i, m_i, r_i) in children:
            Fm = sum(masses[l] for l in range(m_i + 1))
            Fr = sum(masses[l] for l in range(r_i + 1))
            t = e - (e - self.c[m_i]) * Fm / Fr
            num += masses[i] * (e - self.c[i]) * self._n(path + (i,), t, masses)
        if isinstance(e, Dual):
            E = sum(
                masses[l]
                * Dual(max(F(0), e.v - self.c[l]), (e.d if e.v - self.c[l] > 0 else F(0)))
                for l in range(self.k)
            )
        else:
            E = sum(masses[l] * max(F(0), e - self.c[l]) for l in range(self.k))
        return self.K + num / E


def engine_score(seller, K, tol=F(1, 10**10)):
    """Exact zero-width canonical score interval (monotone sellers)."""
    env = ck.ExactCanonicalEnv(seller, K)
    lo, hi, _ = env.score_interval(tol=tol, max_splits=400)
    assert lo == hi, (lo, hi)
    return lo


def build_tie_seller(q, F1, F2, c1, c2):
    """k=4 seller whose score-path node u = theta_3(1) carries an exact
    internal qualifier tie (u-c1)F1 = (u-c2)F2."""
    u = (c1 * F1 - c2 * F2) / (F1 - F2)
    c3 = 1 - F2 * (1 - u)
    c = [F(0), c1, c2, c3]
    f = [q, F1 - q, F2 - F1, 1 - F2]
    return ck.ExactSeller.from_cf(c, f), u


def tangent_rates_ell2(c1, c2):
    """Variant-A mean-preserving tangent at ell=2: r0=c1-c2, r1=c2, r2=-c1."""
    return [c1 - c2, c2, -c1, F(0)]


def check_part_d():
    q, F1, F2 = F(1, 3), F(3, 8), F(7, 15)
    c1, c2, K = F(2, 5), F(9, 20), F(5)
    seller, u = build_tie_seller(q, F1, F2, c1, c2)
    c = list(seller.c)
    f = [F(x) for x in seller.f]
    F_ = list(seller.F)
    r = tangent_rates_ell2(c1, c2)

    # --- exact structure of the treatment seller ---
    assert sum(r, F(0)) == 0                                   # mass preserved
    assert sum((r[j] * c[j] for j in range(4)), F(0)) == 0      # mean preserved
    assert (u - c1) * F_[1] == (u - c2) * F_[2]                 # exact internal tie
    th1 = seller.theta_at(F(1))
    assert th1[2][0] == u                                       # score-path node
    th12 = th1[0][0]
    assert th1[1][0] == th12                                    # ranks 1,2 share threshold
    thu = seller.theta_at(u)
    assert thu[1][0] == c1                                      # tied qualifier puts theta_2(u) at c1
    d = seller.d
    v_act = d / K
    assert th12 < v_act < min(u, c1)                            # ranks 1,2 inactive, rank 3 live
    env0 = ck.ExactCanonicalEnv(seller, K)
    assert env0.n_interval(th12) == (F(0), F(0))                # inactive ranks score 0
    lo_u, hi_u = env0.n_interval(u)
    assert lo_u == hi_u and lo_u > 0                            # live rank scores positive
    # root-level comparisons strict (no root tie)
    pi1 = (1 - c1) * F_[1]
    pi2 = (1 - c2) * F_[2]
    assert pi1 < pi2 < q

    mir = FrozenMirror(seller, K)
    S0 = mir.score(f)
    eng0 = engine_score(seller, K)
    assert S0 == eng0                                           # mirror exact at eps=0

    D = mir.score([Dual(f[i], r[i]) for i in range(4)]).d
    assert D < 0                                                # frozen derivative negative
    assert -D > 0                                               # D(-r) = -D(r) > 0

    # --- one-sided exact comparisons at two step sizes ---
    for delta in (F(1, 10**5), F(1, 10**6)):
        fp = [f[i] + delta * r[i] for i in range(4)]
        fm = [f[i] - delta * r[i] for i in range(4)]
        assert min(fp) > 0 and min(fm) > 0
        eng_p = engine_score(ck.ExactSeller.from_cf(list(c), fp), K)
        eng_m = engine_score(ck.ExactSeller.from_cf(list(c), fm), K)
        mir_p = mir.score(fp)
        mir_m = mir.score(fm)
        fd_p = (eng_p - S0) / delta
        fd_m = (eng_m - S0) / (-delta)
        # + side: frozen stays below true but its derivative is wrong at first order
        assert eng_p > mir_p
        assert fd_p - D > F(2, 1000)
        # - side: frozen certificate overshoots the true score, with a sign flip
        assert mir_m > S0 > eng_m
        assert eng_m < mir_m
        assert fd_m - D > F(1, 10)
        # false exclusion: positive frozen derivative along feasible -r,
        # yet the true score decreases along -r
        assert -D > 0 and mir_m > S0 and eng_m < S0
        print(
            "  delta=1e%d  D(r)=%.6f  fd+=%.6f  fd-=%.6f  mir(-d)-S0=%.3e  S0-eng(-d)=%.3e"
            % (
                len(str(delta.denominator)) - 1,
                float(D),
                float(fd_p),
                float(fd_m),
                float(mir_m - S0),
                float(S0 - eng_m),
            )
        )
    print("PASS exact tie obstruction (treatment seller)")
    print("  u*=%s c3=%s th12=%s S0=%s D(r)=%s" % (u, c[3], th12, S0, D))

    # --- control: same costs, masses nudged to break the tie ---
    eps = F(1, 1000)
    fc = [f[0], f[1] + eps, f[2] - eps, f[3]]
    cseller = ck.ExactSeller.from_cf(list(c), fc)
    cF = list(cseller.F)
    assert (u - c1) * cF[1] != (u - c2) * cF[2]                 # tie broken
    cmir = FrozenMirror(cseller, K)
    cS0 = cmir.score(fc)
    assert cS0 == engine_score(cseller, K)
    cD = cmir.score([Dual(fc[i], r[i]) for i in range(4)]).d
    errs = {1: [], -1: []}
    for delta in (F(1, 10**4), F(1, 10**5), F(1, 10**6)):
        for sgn in (1, -1):
            fp = [fc[i] + sgn * delta * r[i] for i in range(4)]
            assert min(fp) > 0
            eng = engine_score(ck.ExactSeller.from_cf(list(c), fp), K)
            mS = cmir.score(fp)
            assert eng == mS                                    # exact agreement, no tie
            fd = (eng - cS0) / (sgn * delta)
            errs[sgn].append(abs(fd - cD))
    for sgn in (1, -1):
        for a, b in zip(errs[sgn], errs[sgn][1:]):
            assert b * 5 <= a                                   # error shrinks ~linearly
    print("PASS exact no-tie control (mirror == engine at +-delta, fd->D)")


if __name__ == "__main__":
    check_signed_tree_identities()
    check_stationarity_algebra()
    check_part_d()
    print("ALL MEAN-TANGENT CHECKS PASS")
