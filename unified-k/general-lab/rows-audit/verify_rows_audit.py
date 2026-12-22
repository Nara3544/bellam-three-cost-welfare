"""Exact checks for the ORDER_ROWS flow/rectangle and row-bound audit.

Stdlib only; all logic uses Fraction.  Run with python3 -B.  The analytic
proofs and the meaning of the finite checks are in README.md.
"""
from collections import Counter
from fractions import Fraction as Q


class Seller:
    def __init__(self, a, Y):
        self.m = len(a)
        assert self.m >= 1 and len(Y) == self.m
        self.a = [None] + list(a)
        self.Y = [None] + list(Y)
        assert all(Q(0) < self.a[i] < Q(1) for i in range(1, self.m + 1))
        assert all(self.Y[i] > Q(0) for i in range(1, self.m + 1))
        assert all(self.Y[i] >= self.Y[i + 1] for i in range(1, self.m))
        self.x = self.Y[1]
        self.y = [None] + [self.Y[i] / self.x for i in range(1, self.m + 1)]
        self.r = Q(1) / self.x - Q(1)
        self.s = Q(1) - self.x
        self.P = [Q(1)] * (self.m + 1)
        for i in range(1, self.m + 1):
            self.P[i] = self.P[i - 1] * (Q(1) - self.a[i])
        self.q = self.P[self.m]
        self.c = [Q(0)] * (self.m + 1)
        for i in range(1, self.m + 1):
            self.c[i] = Q(1) - self.x * self.P[i] * self.y[i]
        assert all(self.c[i] < self.c[i + 1] for i in range(self.m))
        assert self.c[self.m] < Q(1)
        self.f = [self.q] + [self.q * self.a[i] / self.P[i]
                             for i in range(1, self.m + 1)]
        self.F = [self.q / self.P[i] for i in range(self.m + 1)]
        assert sum(self.f) == Q(1)
        self.M = sum(self.f[i] * self.c[i] for i in range(self.m + 1))
        self.d = self.M / self.q
        self.delta = self.M / (self.q * self.x)
        self.S = [Q(0)] * (self.m + 1)
        for i in range(1, self.m + 1):
            self.S[i] = self.S[i - 1] + self.a[i] * self.y[i]
        self.U = [None] + [Q(1) - self.x * self.P[i - 1] * self.y[i]
                           for i in range(1, self.m + 1)]
        self.end = self.U[self.m]
        self.cache = {}

    def rho(self, i):
        return self.a[i] / (Q(1) - self.a[i])

    def cutoff(self, i, v):
        return self.c[i] - self.rho(i) * (v - self.c[i])

    def E(self, v):
        return sum((self.f[i] * (v - self.c[i])
                    for i in range(self.m + 1) if v > self.c[i]), Q(0))

    def L(self, v):
        return self.E(v) / (self.q * self.x)


class Node:
    __slots__ = ("v", "w", "rank", "depth", "children")

    def __init__(self, v, w, rank, depth):
        self.v = v
        self.w = w
        self.rank = rank
        self.depth = depth
        self.children = []


def build_tree(s):
    """Ordered adjacent-cutoff tree, with normalized weights and labeled edges."""
    root = Node(Q(1), Q(1), s.m + 1, 0)

    def walk(u):
        h = (Q(1) - u.v) / s.x
        for i in range(1, u.rank):
            if s.c[i] < u.v:
                t = s.cutoff(i, u.v)
                g = s.a[i] * (s.y[i] - h / s.P[i])
                assert g > Q(0)
                assert s.s <= t <= s.end
                child = Node(t, u.w * g / s.L(t), i, u.depth + 1)
                u.children.append((i, child, g))
                walk(child)

    walk(root)
    nodes = []

    def flatten(u):
        nodes.append(u)
        for _, child, _ in u.children:
            flatten(child)

    flatten(root)
    return root, nodes


def raw_parts(s, K, v):
    """Raw value and left derivative, plus derivative-formula intermediates."""
    key = (K, v)
    if key in s.cache:
        return s.cache[key]
    active = [i for i in range(1, s.m + 1) if s.c[i] < v]
    last = active[-1] if active else 0
    E = s.E(v)
    assert E > Q(0)
    F = s.F[last]
    H = K * E - s.M
    correction = Q(0)
    for i in active:
        t = s.cutoff(i, v)
        n, dn, _, _, _ = raw_parts(s, K, t)
        gap = v - s.c[i]
        H += s.f[i] * gap * n
        correction += s.f[i] * (n - s.rho(i) * gap * dn)
    n = H / E
    dn = (K * F + correction - F * n) / E
    result = (n, dn, F, correction, E)
    s.cache[key] = result
    return result


def jet(s, K, v):
    n, dn, _, _, _ = raw_parts(s, K, v)
    return n, dn


def right_at_cost(s, K, r):
    """Right derivative at c_r, computed directly from the entering term."""
    n, left, F, correction, E = raw_parts(s, K, s.c[r])
    F_right = F + s.f[r]
    correction_right = correction + s.f[r] * n
    right = (K * F_right + correction_right - F_right * n) / E
    assert right == left + K * s.f[r] / E
    return n, right


def check_endpoint_screen(s, K):
    # ENDPOINT.md's exact criterion: nonnegative left endpoint slopes.
    assert K * s.s >= s.d
    points = sorted({s.end} | {s.c[i] for i in range(1, s.m + 1)})
    for v in points:
        if s.s < v <= s.end:
            n, dn = jet(s, K, v)
            assert n >= Q(0)
            assert dn >= Q(0)


def row_data(s, K, u, j, counts):
    x = s.x
    y = s.y[j]
    alpha = (Q(1) - u.v) / (x * s.P[j])
    ell = y - alpha
    ts = [None]
    ns = [None]
    ps = [None]
    gs = [None]
    for i in range(1, j + 1):
        t = s.cutoff(i, u.v)
        n, dn = jet(s, K, t)
        if i == j and u.depth == 0 and j > 1 and t == s.c[j - 1]:
            n_right, dn = right_at_cost(s, K, j - 1)
            assert n_right == n
            counts["root_tie_right_slopes"] += 1
        ts.append(t)
        ns.append(n)
        ps.append(x * s.P[i - 1] * dn)
        gs.append(s.a[i] * (s.y[i] - (Q(1) - u.v) / (x * s.P[i])))
    return {"alpha": alpha, "ell": ell, "t": ts, "n": ns,
            "p": ps, "g": gs}


def log1p_upper(x, terms):
    """Rigorous upper bound for log(1+x), using the atanh series tail."""
    if x == 0:
        return Q(0)
    z = x / (Q(2) + x)
    assert Q(0) <= z < Q(1)
    partial = sum((z ** (2 * n + 1) / Q(2 * n + 1)
                   for n in range(terms)), Q(0))
    tail = (Q(2) * z ** (2 * terms + 1)
            / (Q(2 * terms + 1) * (Q(1) - z * z)))
    return Q(2) * partial + tail


def check_log_leq(value, x, counts):
    if x == 0:
        assert value >= Q(0)
        return
    terms = 8
    while True:
        upper = log1p_upper(x, terms)
        if value >= upper:
            counts["log_checks"] += 1
            counts["max_log_terms"] = max(counts["max_log_terms"], terms)
            return
        terms *= 2
        assert terms <= 4096, "logarithm bound did not converge"


def first_strict_drop(s):
    for j in range(2, s.m + 1):
        if s.Y[j] < s.Y[1]:
            return j
    return None


def audit_seller(s, K, counts):
    counts["sellers"] += 1
    check_endpoint_screen(s, K)
    root, nodes = build_tree(s)
    first = first_strict_drop(s)
    x = s.x
    for j in range(1, s.m + 1):
        y = s.y[j]
        b = s.a[j]
        Qj = s.P[j - 1]
        U = s.L(s.c[j])
        D = s.L(s.U[j])
        assert U == s.r + Q(1) - y + s.S[j]
        assert D == s.r + Q(1) - y + s.S[j - 1]
        assert D == U - b * y
        N = K - s.delta / D
        p_or = (K - Qj * N) / D
        assert K - Qj * N == K * (Q(1) - Qj) + Qj * s.delta / D
        assert p_or >= Q(0)

        suffix = [u for u in nodes if u.depth > 0 and u.rank > j]
        for u in nodes:
            if u.depth > 0:
                assert (u.v >= s.c[j]) == (u.rank > j)
        parents = [root] + suffix
        W = sum((u.w for u in suffix), Q(0))
        e = sum((u.w * (y - (Q(1) - u.v) / (x * s.P[j]))
                 for u in suffix), Q(0))
        t = s.S[s.m] - s.S[j]
        assert e + U * W == t
        counts["flow_identities"] += 1

        os_params = None
        if first == j:
            prefix_hazard = sum((s.a[i] for i in range(1, j)), Q(0))
            eta = Q(1) - y
            V = s.r + prefix_hazard + eta
            assert all(s.y[i] == Q(1) for i in range(1, j))
            assert y < Q(1)
            assert D == V
            d_os = s.delta / K
            N_os = Q(1) - d_os / V
            assert N_os > Q(0) and N_os == N / K
            f = Q(1) - prefix_hazard
            assert Q(0) <= f <= Qj
            p_os = (Q(1) - f * N_os) / V
            assert p_os >= Q(0)
            assert p_or / K <= p_os
            os_params = (N_os, p_os)
            counts["order_split_normalizations"] += 1

        for u in parents:
            data = row_data(s, K, u, j, counts)
            alpha = data["alpha"]
            ell = data["ell"]
            assert Q(0) <= alpha <= y <= Q(1)
            assert Q(0) <= ell <= y
            assert ell == (u.v - s.c[j]) / (x * s.P[j])
            for i in range(1, j):
                assert data["t"][i] <= data["t"][j]
                assert data["n"][i] <= data["n"][j]
                counts["cutoff_and_score_order"] += 1
            if u.depth > 0:
                assert data["t"][j] <= u.v
                assert data["n"][j] <= jet(s, K, u.v)[0]
                counts["parent_score_order"] += 1

            B = Q(0)
            for i in range(1, j):
                assert data["g"][i] >= Q(0)
                assert data["p"][i] >= Q(0)
                B += (s.a[i] * Qj / s.P[i]
                      * (data["n"][i] - data["g"][i] * data["p"][i]))
                counts["nonnegative_lower_rows"] += 1
            assert B <= (Q(1) - Qj) * data["n"][j]
            counts["B_bounds"] += 1
            assert data["n"][j] >= N
            assert data["p"][j] <= p_or
            counts["N_and_p_bounds"] += 1

            if u.depth > 0:
                outgoing = sum((g for i, _, g in u.children if i > j), Q(0))
                assert s.L(u.v) == U + ell + outgoing
                counts["denominator_decompositions"] += 1
                nv = jet(s, K, u.v)[0]
                bracket = (y * (K - nv)
                           + ell * (data["n"][j] + b * alpha * data["p"][j])
                           + alpha * B)
                bound = K * y - Qj * alpha * N + b * ell * p_or
                assert bracket <= bound
                counts["nonroot_brackets"] += 1
                if os_params is not None:
                    N_os, p_os = os_params
                    assert bracket / K <= y - Qj * alpha * N_os + b * ell * p_os
                    counts["order_split_brackets"] += 1
            else:
                assert alpha == Q(0) and ell == y
                # The root uses d_v=0, not K-n(1).
                root_bracket = (ell * (data["n"][j] + b * alpha * data["p"][j])
                                + alpha * B)
                assert root_bracket == y * data["n"][j]
                counts["root_brackets"] += 1

        # Only depth-one suffix children are needed for the rectangle proof.
        root_children = {i: child for i, child, _ in root.children}
        Bden = U + y - s.y[s.m]
        assert Bden > Q(0)
        cumulative = Q(0)
        rectangle = Q(0)
        depth_one_weight = Q(0)
        for i in range(j + 1, s.m + 1):
            child = root_children[i]
            z = s.a[i] * s.y[i]
            assert child.v == s.U[i]
            assert child.w == z / s.L(child.v)
            assert s.L(child.v) == s.r + Q(1) - s.y[i] + s.S[i - 1]
            assert Bden + cumulative - s.L(child.v) == s.y[i] - s.y[s.m]
            assert Bden + cumulative > Q(0)
            rectangle += z / (Bden + cumulative)
            depth_one_weight += child.w
            cumulative += z
            counts["root_child_rectangles"] += 1
        assert cumulative == t
        assert W >= depth_one_weight >= rectangle
        check_log_leq(rectangle, t / Bden, counts)
        counts["rectangle_bounds"] += 1


def negative_control():
    """First-cost active and terminal-tied, but outside the decline strip."""
    s = Seller([Q(1, 5), Q(1, 10), Q(1, 10)],
               [Q(17, 20), Q(1, 20), Q(1, 20)])
    K = Q(9, 2)
    assert K <= Q(91, 20)
    assert K * s.s > s.d
    assert s.Y[s.m - 1] == s.Y[s.m]
    assert Q(1) - s.Y[s.m] / s.Y[1] == Q(16, 17)
    assert Q(16, 17) > Q(3, 20)
    n, dn = jet(s, K, s.end)
    assert s.end == Q(241, 250)
    assert dn == Q(-21063488, 1382238675)
    assert dn < Q(0)
    print("NEGATIVE_CONTROL outside_FULL_ORDER", "v=", s.end, "left_slope=", dn)


def main():
    counts = Counter()
    negative_control()
    for m in range(2, 9):
        for mask in range(1 << (m - 1)):
            Y = [Q(4, 5)]
            for i in range(m - 1):
                Y.append(Y[-1] - Q((mask >> i) & 1, 100))
            s = Seller([Q(3 + i, 100) for i in range(m)], Y)
            audit_seller(s, Q(9, 2), counts)
    for key in sorted(counts):
        print(key, counts[key])
    print("PASS exact ORDER_ROWS rows-audit checks")


if __name__ == "__main__":
    main()
