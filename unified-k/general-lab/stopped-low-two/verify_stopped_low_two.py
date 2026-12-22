#!/usr/bin/env python3
"""Exact replay for the stopped (retained-set) low-two high-test identity.

Challenges aggregate-low-two/README.md Section 8 (correction to U5) by
deriving the actual external high-test identity with all normalizations,
zero-score and boundary selections, and testing it against the canonical
engine on three exact nine-cost sellers at K = T1.

Run from this directory with assertions enabled:
    python3 -B verify_stopped_low_two.py

All proof assertions use Fraction arithmetic. Floats appear only in
diagnostic printouts and in the float cross-check (canonical FloatCanonicalEnv).
The canonical engine is imported read-only. No git operations or delegated
workers are used; only this directory is written.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T1 = F(448146, 100000)


def diagnostic(x):
    return f"{float(x):.15g}"


def sqrt_bracket_hi(x, scale=10**30):
    """Rational hi with sqrt(x) <= hi, exactly checked."""
    assert x >= 0
    root = isqrt((x.numerator * scale * scale) // x.denominator)
    hi = F(root + 1, scale)
    assert hi * hi >= x
    return hi


# ---------------------------------------------------------------------------
# Exact nine-cost sellers (two inactive positive ranks, six live ranks)
# ---------------------------------------------------------------------------

def build_pair_nine():
    costs = [
        F(0), F(1, 10), F(1, 5), F(19, 64), F(349, 1024),
        F(6259, 16384), F(110269, 262144), F(1916179, 4194304),
        F(32936989, 67108864),
    ]
    masses = [
        F(2278125, 4194304), F(455625, 67108864), F(8656875, 67108864),
        F(759375, 16777216), F(50625, 1048576), F(3375, 65536),
        F(225, 4096), F(15, 256), F(1, 16),
    ]
    return ck.ExactSeller.from_cf(costs, masses)


def build_capped_nine_peak():
    d, live_mass = F(1, 9), F(1, 40000)
    costs = [F(0), F(3, 55), F(1, 11)] + [
        d + F(j, 10000) for j in [-3, -2, -1, 1, 2, 3]
    ]
    masses = [F(4, 11), F(1, 2), F(59989, 440000)] + [live_mass / 6] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(864011, 21780000)
    return seller


def build_nine_sign():
    third = F(2, 3)
    costs = [F(0), F(1, 3), F(9, 20)] + [third + F(j, 100) for j in [-3, -2, -1, 1, 2, 3]]
    masses = [F(1, 2), F(1, 1000), F(449, 1000)] + [F(1, 120)] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(14143, 60000)
    return seller


def params(seller, K):
    q, p, s = seller.f[:3]
    c, b = seller.c[1:3]
    M = seller.M
    F1, FF = seller.F[1], seller.F[2]
    W = p * c + s * b
    H = p + s
    A = b * FF - W
    vstar = (b * FF - c * F1) / s
    return {"q": q, "p": p, "s": s, "c": c, "b": b, "M": M, "K": K,
            "F1": F1, "F": FF, "W": W, "H": H, "A": A, "vstar": vstar,
            "h": M / (q * K), "d": seller.d}


# ---------------------------------------------------------------------------
# Exact right-endpoint recursive envelope (gap-free candidate)
# ---------------------------------------------------------------------------

class RecEnv:
    """n_rec(v) = max(0, psi_rec(v)) computed by exact recursion on decreasing
    values. Below c_1 this is the exact engine value; above, it equals the true
    n_K(v) iff the running max up to v is attained at v (zero gap). Everywhere
    n_K(v) >= n_rec(v), so n_rec lower-bounds the true envelope."""

    def __init__(self, seller, K, cap=100000):
        self.s = seller
        self.K = K
        self.cache = {}
        self.cap = cap
        self.count = 0

    def n(self, v):
        s = self.s
        if v <= 0:
            return F(0)
        if v in self.cache:
            return self.cache[v]
        self.count += 1
        if self.count > self.cap:
            raise RuntimeError(f"recursion cap at v={diagnostic(v)}")
        if v <= s.c[1]:
            val = self.K - s.d / v
            if val < 0:
                val = F(0)
            self.cache[v] = val
            return val
        th = s.theta_at(v)
        num = -s.M
        for idx, (t, mi, ri) in enumerate(th):
            i = idx + 1
            if ri < 0 or t <= 0 or s.c[i] >= v:
                continue
            gain = s.f[i] * (v - s.c[i])
            if gain <= 0:
                continue
            num += gain * self.n(t)
        val = self.K + num / s.E(v)
        if val < 0:
            val = F(0)
        self.cache[v] = val
        return val

    def psi(self, v):
        """Raw source at v under recursive child scores (v > c_1)."""
        s = self.s
        th = s.theta_at(v)
        num = -s.M
        for idx, (t, mi, ri) in enumerate(th):
            i = idx + 1
            if ri < 0 or t <= 0 or s.c[i] >= v:
                continue
            gain = s.f[i] * (v - s.c[i])
            if gain <= 0:
                continue
            num += gain * self.n(t)
        return self.K + num / s.E(v)


# ---------------------------------------------------------------------------
# Exact retained tree (placement A: nodes at cutoff values)
# ---------------------------------------------------------------------------

def build_retained_tree(seller, K, max_nodes=600):
    """Retained set R: root at v=1 (weight 1) plus all occurrences reached via
    live edges (ranks >= 3) only, stopping before inactive edges (ranks 1,2).

    Exact retention rule: a live edge is retained iff its gain is positive and
    its cutoff t satisfies t > h = M/(qK). This is exact because n_K(t) > 0
    iff t > h (n_K is nondecreasing, n_K = max(0, K - M/(qt)) exactly on
    (0, c_1], and n_K(c_1) > 0 when h < c_1). Zero-score children (t <= h) are
    omitted and contribute exactly 0.
    """
    q, M = seller.q, seller.M
    h = M / (q * K)
    nodes = [{"v": F(1), "w": F(1), "parent": None, "rank": None,
              "depth": 0, "children": [], "zero_live": []}]
    queue = [0]
    while queue:
        vi = queue.pop(0)
        v = nodes[vi]["v"]
        if len(nodes) > max_nodes:
            raise RuntimeError("node cap hit")
        th = seller.theta_at(v)
        for idx, (t, mi, ri) in enumerate(th):
            rank = idx + 1
            c_rank = seller.c[rank]
            if c_rank >= v:
                continue
            gain = seller.f[rank] * (v - c_rank)
            if gain <= 0:
                continue
            if rank <= 2:
                continue  # inactive edge: stop before it (term kept separately)
            if t <= h:
                nodes[vi]["zero_live"].append((rank, gain, t))
                continue  # zero-score child: omitted, contributes exactly 0
            assert t > 0 and ri >= 0
            w = nodes[vi]["w"] * gain / seller.E(t)
            ni = len(nodes)
            nodes.append({"v": t, "w": w, "parent": vi, "rank": rank,
                          "depth": nodes[vi]["depth"] + 1, "children": [],
                          "zero_live": []})
            nodes[vi]["children"].append(ni)
            queue.append(ni)
    return nodes, h


def inactive_term(seller, env, K, v, rec, tol, splits, use_engine=True):
    """I_un(v) = sum_{j in {1,2}} f_j (v-c_j)^+ n_K(theta_j(v)) (unnormalized).

    Equals the aggregate-low-two low charge L(v) exactly for v > b. For
    v <= b it is the boundary term (clipped gains; only rank 1 for c < v <= b;
    zero for v <= c). Child scores: below-c closed form when theta <= c_1
    (engine-exact), else engine zero-width interval, else recursive value.
    """
    total = F(0)
    for idx, (t, mi, ri) in enumerate(seller.theta_at(v)):
        rank = idx + 1
        if rank > 2:
            break
        c_rank = seller.c[rank]
        if c_rank >= v:
            continue
        gain = seller.f[rank] * (v - c_rank)
        if gain <= 0:
            continue
        if t <= 0 or ri < 0:
            n = F(0)
        elif t <= seller.c[1]:
            n = max(F(0), K - seller.d / t)  # engine-exact below c_1
        elif use_engine:
            lo, hi = env.n_interval(t, tol=tol, max_splits=splits)
            assert lo == hi, f"non-zero-width inactive cutoff at v={diagnostic(v)}"
            n = lo
        else:
            n = rec.n(t)
        total += gain * n
    return total


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------

def check_hypotheses(label, builder):
    seller = builder()
    par = params(seller, T1)
    K, q, M, c, b, h = par["K"], par["q"], par["M"], par["c"], par["b"], par["h"]
    assert seller.k == 9
    assert h < c  # attaining-seller hypothesis from INACTIVE_TRANSFER
    FF = par["F"]
    for i in range(3, seller.k):
        assert (1 - b) * FF >= (1 - seller.c[i]) * seller.F[i]  # high contact at b
    root = seller.theta_at(F(1))
    assert len(root) == seller.k - 1
    assert root[0][0] == 0 and root[1][0] == 0  # ranks 1,2 inactive at root
    n_c = K - M / (q * c)
    assert n_c > 0
    env = ck.ExactCanonicalEnv(seller, K)
    assert env.n_interval(c) == (n_c, n_c)  # engine-exact below-c value at c
    # live root cutoffs: qualifier r_i >= 2 and cutoff >= b (high contact)
    for idx, (t, mi, ri) in enumerate(root):
        i = idx + 1
        if i <= 2:
            continue
        assert ri >= 2 and t >= b and t > h
    print(f"PASS {label}: k=9, h<c, high contact at b, ranks 1-2 inactive at root, "
          f"six live root cutoffs in [b, c_8) with qualifier r_i>=2 and score>0")
    return seller, par, env


def check_tree_and_flow(label, seller, par, env):
    K, q, M, c, b, h = par["K"], par["q"], par["M"], par["c"], par["b"], par["h"]
    nodes, h2 = build_retained_tree(seller, K)
    assert h2 == h
    nonroot = [nd for nd in nodes if nd["parent"] is not None]
    # high-contact cutoff bound at every retained node: live cutoffs >= b
    for nd in nodes:
        v = nd["v"]
        if v <= b:
            continue
        for idx, (t, mi, ri) in enumerate(seller.theta_at(v)):
            rank = idx + 1
            if rank <= 2 or seller.c[rank] >= v:
                continue
            assert ri >= 2 and t >= b, f"live cutoff below b at v={diagnostic(v)}"
    # no boundary nodes on these sellers (placement A + high contact => values >= b)
    boundary = [nd for nd in nonroot if nd["v"] <= b]
    assert not boundary, f"boundary nodes present: {[diagnostic(nd['v']) for nd in boundary]}"
    v_min = min(nd["v"] for nd in nonroot)
    assert v_min > b
    # zero-score live selections
    n_zero = sum(len(nd["zero_live"]) for nd in nodes)
    # flow identity (exact, gains only): q * sum_R w v = E(1) - G_disc - G_inact
    G_disc = F(0)
    G_inact = F(0)
    for nd in nodes:
        v = nd["v"]
        child_ranks = {nodes[ch]["rank"] for ch in nd["children"]}
        for idx, (t, mi, ri) in enumerate(seller.theta_at(v)):
            rank = idx + 1
            c_rank = seller.c[rank]
            if c_rank >= v:
                continue
            gain = seller.f[rank] * (v - c_rank)
            if gain <= 0:
                continue
            if rank <= 2:
                G_inact += nd["w"] * gain
            elif rank not in child_ranks:
                G_disc += nd["w"] * gain
    lhs = q * sum(nd["w"] * nd["v"] for nd in nodes)
    rhs = seller.E(F(1)) - G_disc - G_inact
    assert lhs == rhs, "flow identity fails"
    H_R = sum(nd["w"] for nd in nonroot)
    M1 = sum(nd["w"] * nd["v"] for nd in nonroot)
    G_live_root = sum(seller.f[i] * (1 - seller.c[i]) for i in range(3, seller.k))
    Z_live = G_live_root / q
    assert M1 <= Z_live  # first moment bounded by live root gains / q
    assert H_R < M1 / h  # every retained value > h
    assert H_R <= M1 / v_min  # sharper: every retained value >= v_min
    assert M1 / v_min <= Z_live / b  # v_min > b
    print(f"PASS {label} tree+flow: {len(nodes)} nodes (nonroot {len(nonroot)}), "
          f"max depth {max(nd['depth'] for nd in nodes)}, zero-score live edges {n_zero}, "
          f"no boundary nodes (v_min={diagnostic(v_min)} > b={diagnostic(b)}); "
          f"flow identity exact; H_R={diagnostic(H_R)} < M1/h={diagnostic(M1/h)} "
          f"<= Z_live/h={diagnostic(Z_live/h)}; M1={diagnostic(M1)} <= Z_live={diagnostic(Z_live)}")
    return nodes, H_R, M1, v_min, Z_live, G_live_root


def exact_sources_inactive(label, seller, par, env, nodes, rec, tol, splits,
                           engine_inactive=True):
    K, q, M = par["K"], par["q"], par["M"]
    nonroot = [nd for nd in nodes if nd["parent"] is not None]
    H_R = sum(nd["w"] for nd in nonroot)
    sum_wE = sum(nd["w"] * seller.E(nd["v"]) for nd in nonroot)
    sources = K * sum_wE - M * H_R  # exact rational
    inact = F(0)
    for nd in nodes:
        inact += nd["w"] * inactive_term(seller, env, K, nd["v"], rec, tol, splits,
                                         use_engine=engine_inactive)
    return sources, inact, H_R


def check_identity_exact(label, seller, par, env, nodes, rec, tol, splits):
    """Full exact engine verification (pair-nine, capped-nine-peak): every
    retained node has zero-width engine n and psi equal to n_rec (gap exactly
    0), and the engine score equals sources + inactive exactly."""
    K, q, M, c, b = par["K"], par["q"], par["M"], par["c"], par["b"]
    sources, inact, H_R = exact_sources_inactive(label, seller, par, env, nodes, rec,
                                                 tol, splits, engine_inactive=True)
    # per-node engine verification: n_K(v) = psi(v) = n_rec(v), zero width
    for nd in nodes:
        if nd["parent"] is None:
            continue
        v = nd["v"]
        n_rec = rec.n(v)
        lo, hi = env.n_interval(v, tol=tol, max_splits=splits)
        assert lo == hi == n_rec, f"n mismatch at v={diagnostic(v)}"
        plo, phi = env.psi_interval_at(v, tol=tol, max_splits=splits)
        assert plo == phi == n_rec, f"psi mismatch at v={diagnostic(v)}"
        # gap exactly zero: node sits at a maximizing argument
    # root: raw psi(1) from the engine score; root gap zero by definition
    S_lo, S_hi, _ = env.score_interval(tol=tol, max_splits=splits)
    assert S_lo == S_hi
    S = S_lo
    E1 = seller.E(F(1))
    psi1 = K + (S - M) / E1
    assert E1 * psi1 == K * E1 - M + S  # root raw equation (exact identity)
    # recursive score equals engine score (gap-free everywhere relevant)
    th = seller.theta_at(F(1))
    S_rec = F(0)
    for idx, (t, mi, ri) in enumerate(th):
        i = idx + 1
        if ri < 0 or t <= 0:
            continue
        S_rec += seller.f[i] * (1 - seller.c[i]) * rec.n(t)
    assert S_rec == S, f"recursive score {diagnostic(S_rec)} != engine {diagnostic(S)}"
    # the stopped identity, exact: S = sources + inactive + 0 (gap sum zero)
    assert S == sources + inact, f"identity fails: {diagnostic(S)} vs {diagnostic(sources + inact)}"
    print(f"PASS {label} identity EXACT: S={diagnostic(S)} = sources {diagnostic(sources)} "
          f"+ inactive {diagnostic(inact)} + gap sum 0; all {len(nodes)-1} retained nodes "
          f"have zero-width engine n=psi=n_rec (maximizing arguments); S_rec == S")
    return S, sources, inact


def check_identity_ninesign(label, seller, par, env, nodes, rec):
    """nine-sign: exact algebraic identity for the recursive scores plus rigorous
    engine containment at every feasible point; live-region cutoffs above c_3
    are intractable for the exact engine (timing evidence printed)."""
    K, q, M, c, b = par["K"], par["q"], par["M"], par["c"], par["b"]
    c3 = seller.c[3]
    sources, inact, H_R = exact_sources_inactive(label, seller, par, env, nodes, rec,
                                                 F(1, 10**8), 1500, engine_inactive=True)
    # recursive score and the exact algebraic identity S_rec = sources + inactive
    th = seller.theta_at(F(1))
    S_rec = F(0)
    root_gains = []
    for idx, (t, mi, ri) in enumerate(th):
        i = idx + 1
        if ri < 0 or t <= 0:
            continue
        g = seller.f[i] * (1 - seller.c[i])
        root_gains.append((i, t, g))
        S_rec += g * rec.n(t)
    assert S_rec == sources + inact, "algebraic identity S_rec = sources + inactive fails"
    print(f"PASS {label} algebraic identity EXACT: S_rec={diagnostic(S_rec)} "
          f"= sources {diagnostic(sources)} + inactive {diagnostic(inact)}")
    # engine containment at root cutoffs. The exact engine's branch-and-bound
    # cost grows exponentially with the segment index on this seller: measured
    # here, theta=0.6739 takes ~14s at tol=1e-3 while theta>=0.684 did not
    # finish within 25 min at tol=1e-3/splits=30 (nor within 240s at
    # tol=1e-2/splits=5). Containment is therefore attempted only for
    # theta <= 0.68; higher cutoffs are float-diagnostic only (their root
    # gains are ~2.5e-3, so even a unit envelope error moves S by <3e-3).
    ENGINE_CUTOFF_CAP = F(68, 100)
    resid_hi = F(0)
    skipped = []
    for i, t, g in root_gains:
        n_rec = rec.n(t)
        if t > ENGINE_CUTOFF_CAP:
            skipped.append((i, t, g, n_rec))
            print(f"  root rank {i} theta={diagnostic(t)}: exact engine intractable "
                  f"(see note); n_rec={diagnostic(n_rec)} float-diagnostic only")
            continue
        if t < c3:
            tol, splits = F(1, 10**6), 300
        else:
            tol, splits = F(1, 10**3), 30
        import time
        t0 = time.time()
        lo, hi = env.n_interval(t, tol=tol, max_splits=splits)
        dt = time.time() - t0
        assert lo <= n_rec <= hi, f"n_rec outside engine interval at rank {i}"
        resid_hi += g * (hi - n_rec)
        print(f"  root rank {i} theta={diagnostic(t)}: n_rec={diagnostic(n_rec)} "
              f"engine=[{diagnostic(lo)},{diagnostic(hi)}] w={diagnostic(hi-lo)} "
              f"lo==n_rec:{lo == n_rec} time={dt:.1f}s")
    for i, t, g, n_rec in skipped:
        st = ck.float_seller_from_aY([float(x) for x in seller.a], [float(x) for x in seller.Y])
        fenv = ck.FloatCanonicalEnv(st, float(K), n_grid=256, check_grid=48)
        n_float = fenv.n(float(t))
        print(f"    float diagnostic rank {i}: n_float={n_float:.9f} vs n_rec={diagnostic(n_rec)} "
              f"diff={n_float - float(n_rec):.3e} (gain {diagnostic(g)})")
    # per-node containment for retained nodes below c_3 (engine-feasible segment)
    n_below = 0
    max_w = F(0)
    for nd in nodes:
        if nd["parent"] is None or nd["v"] >= c3:
            continue
        v = nd["v"]
        n_rec = rec.n(v)
        lo, hi = env.n_interval(v, tol=F(1, 10**8), max_splits=600)
        assert lo <= n_rec <= hi, f"n_rec outside engine interval at v={diagnostic(v)}"
        plo, phi = env.psi_interval_at(v, tol=F(1, 10**8), max_splits=600)
        assert plo <= n_rec <= phi, f"psi interval excludes n_rec at v={diagnostic(v)}"
        max_w = max(max_w, hi - lo, phi - plo)
        n_below += 1
    print(f"  per-node containment below c_3={diagnostic(c3)}: {n_below} nodes, "
          f"max interval width {diagnostic(max_w)}; nodes >= c_3: "
          f"{sum(1 for nd in nodes if nd['parent'] is not None and nd['v'] >= c3)} "
          f"(exact engine intractable there; float cross-check below)")
    # residual: S_true - S_rec = sum w_v GAP(v) in [0, resid_hi] on the feasible
    # root cutoffs (rigorous); skipped cutoffs contribute only via float evidence
    print(f"  residual bound from feasible root cutoffs: S_true - S_rec in [0, {diagnostic(resid_hi)}]"
          f" (rigorous on attempted cutoffs; {len(skipped)} intractable cutoffs float-diagnostic)")
    # float cross-check of the full identity
    st = ck.float_seller_from_aY([float(x) for x in seller.a], [float(x) for x in seller.Y])
    fenv = ck.FloatCanonicalEnv(st, float(K), n_grid=256, check_grid=48)
    S_float, _, _ = fenv.score()
    diff = S_float - float(S_rec)
    print(f"  float cross-check: S_float={S_float:.12f} vs S_rec={diagnostic(S_rec)} "
          f"diff={diff:.3e} (float noise; true diff = gap sum >= 0)")
    assert abs(diff) < 1e-6
    return S_rec, sources, inact, resid_hi


def check_telescoping(label, seller, par, env, nodes, rec):
    """Section 8's discarded-subtree telescoping claim, verified exactly on the
    deepest positive inactive subtree found (recursive values; pure algebra)."""
    K, q, M = par["K"], par["q"], par["M"]
    h = par["h"]

    def build_subtree(t0, w0, rank0, cap=400):
        sub = [{"v": t0, "w": w0, "parent": None, "rank": rank0, "children": []}]
        queue = [0]
        while queue:
            ui = queue.pop(0)
            u = sub[ui]["v"]
            if len(sub) > cap:
                raise RuntimeError("subtree cap")
            for idx, (tt, mi, ri) in enumerate(seller.theta_at(u)):
                r2 = idx + 1
                if seller.c[r2] >= u:
                    continue
                g2 = seller.f[r2] * (u - seller.c[r2])
                if g2 <= 0 or tt <= h:
                    continue
                w2 = sub[ui]["w"] * g2 / seller.E(tt)
                ni = len(sub)
                sub.append({"v": tt, "w": w2, "parent": ui, "rank": r2, "children": []})
                sub[ui]["children"].append(ni)
                queue.append(ni)
        return sub

    # search all retained nodes and inactive ranks; keep the deepest subtree
    best = None
    for nd in nodes:
        if nd["parent"] is None:
            continue
        v = nd["v"]
        for idx, (t, mi, ri) in enumerate(seller.theta_at(v)):
            rank = idx + 1
            if rank > 2:
                break
            if seller.c[rank] >= v:
                continue
            gain = seller.f[rank] * (v - seller.c[rank])
            if gain > 0 and t > h and ri >= 0 and rec.n(t) > 0:
                w_child = nd["w"] * gain / seller.E(t)
                sub = build_subtree(t, w_child, rank)
                if best is None or len(sub) > len(best[4]):
                    best = (nd, rank, t, gain, sub)
    assert best, "no positive inactive subtree found"
    nd, rank, t, gain, sub = best
    v = nd["v"]
    w_child = nd["w"] * gain / seller.E(t)
    # telescoping: incoming edge contribution = sum of signed local sources + gaps
    # w_child*E(t)*n_rec(t) = K*sum_sub w E - M*sum_sub w + sum_sub w*bracket_rec
    lhs = w_child * seller.E(t) * rec.n(t)
    sum_wE = sum(x["w"] * seller.E(x["v"]) for x in sub)
    sum_w = sum(x["w"] for x in sub)
    bracket_sum = F(0)
    for x in sub:
        u = x["v"]
        # bracket_rec(u) = E(u)*(n_rec(u) - psi_rec(u)) >= 0 (clipping included)
        if u <= seller.c[1]:
            psi_rec = K - seller.d / u
        else:
            psi_rec = rec.psi(u)
        bracket = seller.E(u) * (rec.n(u) - psi_rec)
        assert bracket >= 0
        bracket_sum += x["w"] * bracket
    rhs = K * sum_wE - M * sum_w + bracket_sum
    assert lhs == rhs, f"telescoping fails: {diagnostic(lhs)} vs {diagnostic(rhs)}"
    # and the incoming edge contribution equals the parent's inactive term share
    parent_term = nd["w"] * gain * rec.n(t)
    assert parent_term == lhs
    print(f"PASS {label} telescoping EXACT: discarded rank-{rank} subtree below "
          f"v={diagnostic(v)} ({len(sub)} nodes): incoming edge contribution "
          f"{diagnostic(lhs)} = signed local sources {diagnostic(K*sum_wE - M*sum_w)} "
          f"+ gap/clipping brackets {diagnostic(bracket_sum)}")


def check_uniform_bound(label, seller, par, env, nodes, H_R, M1, v_min, Z_live,
                        G_live_root, sources, inact):
    """Uniform retained-source + mixed-charge bound via live flow moments."""
    K, q, M, c, b, p, s = (par[z] for z in ("K", "q", "M", "c", "b", "p", "s"))
    A = par["A"]
    E1 = seller.E(F(1))
    # sources <= (K*E1 - M) * M1 <= max(0, K*E1 - M) * G_live_root / q
    src_moment = (K * E1 - M) * M1
    src_uniform = max(F(0), K * E1 - M) * G_live_root / q
    assert sources <= src_moment <= src_uniform or sources <= src_uniform
    assert sources <= src_moment
    assert src_moment <= src_uniform or K * E1 - M < 0
    # mixed charge (aggregate-low-two section 3 constants) with weights w_v:
    # sum_{v in R, v>b} w_v L(v) <= H_R * (L1max + s*N_b*(1-b) + Lmax)
    L1max_hi = K * q * c + M - 2 * (sqrt_bracket_hi(K * M * q * c) - F(1, 10**30))
    Lmax_hi = K * A + M - 2 * (sqrt_bracket_hi(K * M * A) - F(1, 10**30))
    Nblo, Nbhi = env.n_interval(b, tol=F(1, 10**8), max_splits=1500)
    mixed_HR = H_R * (L1max_hi + s * Nbhi * (1 - b) + Lmax_hi)
    mixed_vmin = (M1 / v_min) * (L1max_hi + s * Nbhi * (1 - b) + Lmax_hi)
    mixed_uniform = (Z_live / b) * (L1max_hi + s * Nbhi * (1 - b) + Lmax_hi)
    assert inact <= mixed_HR <= mixed_vmin <= mixed_uniform
    total_uniform = src_uniform + mixed_uniform
    actual = sources + inact
    print(f"PASS {label} uniform bound: sources {diagnostic(sources)} <= {diagnostic(src_moment)}"
          f" <= {diagnostic(src_uniform)}; inactive {diagnostic(inact)} <= {diagnostic(mixed_HR)}"
          f" <= {diagnostic(mixed_vmin)} <= {diagnostic(mixed_uniform)}; "
          f"total uniform {diagnostic(total_uniform)} vs actual {diagnostic(actual)} "
          f"(slack x{diagnostic(total_uniform / actual) if actual > 0 else 'inf'})")
    return total_uniform, actual


def main():
    print("=== Stopped low-two: retained-set high-test identity replay (K=T1) ===")
    results = {}
    for label, builder in [("pair-nine", build_pair_nine),
                           ("capped-nine-peak", build_capped_nine_peak),
                           ("nine-sign", build_nine_sign)]:
        seller, par, env = check_hypotheses(label, builder)
        rec = RecEnv(seller, T1)
        nodes, H_R, M1, v_min, Z_live, G_live_root = check_tree_and_flow(label, seller, par, env)
        if label in ("pair-nine", "capped-nine-peak"):
            S, sources, inact = check_identity_exact(label, seller, par, env, nodes, rec,
                                                     F(1, 10**10), 2000)
        else:
            S, sources, inact, resid_hi = check_identity_ninesign(label, seller, par, env,
                                                                   nodes, rec)
        check_telescoping(label, seller, par, env, nodes, rec)
        total_uniform, actual = check_uniform_bound(label, seller, par, env, nodes, H_R, M1,
                                                    v_min, Z_live, G_live_root, sources, inact)
        results[label] = (S, sources, inact, total_uniform, actual)
        # float cross-check of the full identity on every seller
        st = ck.float_seller_from_aY([float(x) for x in seller.a], [float(x) for x in seller.Y])
        fenv = ck.FloatCanonicalEnv(st, float(T1), n_grid=256, check_grid=48)
        S_float, _, _ = fenv.score()
        diff = S_float - float(sources + inact)
        print(f"  float cross-check {label}: S_float={S_float:.12f} vs sources+inactive="
              f"{diagnostic(sources + inact)} diff={diff:.3e}")
        assert abs(diff) < 1e-6
    print("\nSummary (S = sources + inactive + gap sum):")
    for label, (S, sources, inact, total_uniform, actual) in results.items():
        print(f"  {label}: S={diagnostic(S)} sources={diagnostic(sources)} "
              f"inactive={diagnostic(inact)} uniform-bound={diagnostic(total_uniform)}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
