#!/usr/bin/env python3
"""Stationary-diagonal reductions at K*=204903/45097; run with -B, not -O.

Modes: identities, scalar, mean, shell, all.  Only standard-library exact
arithmetic is used in proof paths.  The shell and mean modes are pilots;
their reports must not be read as global coverage.
"""
import argparse
import sys
import time
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")
if not hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits = lambda n: None

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from a2_hessian import AD, CENTER, I, SCALE

K_STAR = Q(204903, 45097)
TAU_STAR = Q(204903, 250000)
KAPPA = Q(91, 20)
A_BOX = (Q(139, 512), Q(719, 512))
R_BOX = (Q(9, 1024), Q(73, 64))
X_BOX = (1 / (1 + R_BOX[1]), 1 / (1 + R_BOX[0]))
Q_MIN = (1 + R_BOX[0]) / (K_STAR * (A_BOX[1] + A_BOX[1] ** 2 / 4))


def components(al, x):
    """Actual equal-profit diagonal tree B and L=SG, generically typed."""
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = 0 * al[0]
    SG = 0 * al[0]
    one = 1 + 0 * al[0]

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, one, one)
    return 1 + M * SM, SG


def ratio(al, x):
    B, L = components(al, x)
    return B / (B + L)


class Jet:
    """First-order forward AD over the outward dyadic interval class I."""
    def __init__(self, v, g=None):
        if isinstance(v, Jet):
            self.v, self.g = v.v, v.g
        else:
            self.v = I(v)
            self.g = [I(0)] * 8 if g is None else g

    @classmethod
    def var(cls, j, v):
        return cls(v, [I(int(i == j)) for i in range(8)])

    def __neg__(self):
        return Jet(-self.v, [-a for a in self.g])

    def __add__(self, other):
        other = Jet(other)
        return Jet(self.v + other.v,
                   [a + b for a, b in zip(self.g, other.g)])

    __radd__ = __add__

    def __sub__(self, other):
        return self + -Jet(other)

    def __rsub__(self, other):
        return Jet(other) + -self

    def __mul__(self, other):
        other = Jet(other)
        return Jet(self.v * other.v,
                   [self.v * b + other.v * a
                    for a, b in zip(self.g, other.g)])

    __rmul__ = __mul__

    def inv(self):
        v = self.v.inv()
        vv = v * v
        return Jet(v, [-vv * g for g in self.g])

    def __truediv__(self, other):
        return self * Jet(other).inv()


def eval_box(lo, hi):
    v = [Jet.var(i, I.bounds(lo[i], hi[i])) for i in range(8)]
    return ratio(v[:7], v[7])


def wave_modules():
    root = HERE.parent
    wave = root / "wave3" / "teamB_localization"
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(wave))
    from verify_unified import Dual, Seller
    from verify_dilution import ordered_tree
    from verify_endpoint import jet
    from verify_first import radial
    return Dual, Seller, ordered_tree, jet, radial


def hazard_variation(Dual, s, K, j=7):
    """Direct d/db raw-score variation, with da_j/db=1 (not a switch)."""
    P = [Dual(1)]
    for i, a in enumerate(s.a, 1):
        P.append(P[-1] * (1 - Dual(a, 1 if i == j else 0)))
    F = [P[-1] / p for p in P]
    f = [F[0]] + [y - x for x, y in zip(F, F[1:])]
    c = [Dual(0)] + [1 - p * y for p, y in zip(P[1:], s.Y)]
    M = sum(h * z for h, z in zip(f, c))

    def visit(v, end):
        sh = Dual(0)
        for i in range(1, end):
            gap = v - c[i]
            sh += f[i] * gap * visit(c[i] - gap * f[i] / F[i - 1], i)
        if end == s.k:
            return sh
        return K + (sh - M) / sum(f[i] * (v - c[i]) for i in range(end))

    return visit(Dual(1), s.k)


def check_identity(a, x, label, Dual, Seller, ordered_tree, jet, radial):
    a = list(a)
    s = Seller(a, [x] * 7)
    B, L = components(a, x)
    K = B / L
    tree = ordered_tree(s)
    H = sum(w for v, w in tree) - 1
    b = s.a[-1]
    qx = s.q * x
    N = jet(s, K, 1 - s.P[-2] * x)[0]
    E7 = qx * (N + H) - (1 + H) / (1 - b)
    Er = H + sum(w * (K - jet(s, K, v)[0]) for v, w in tree[1:]) - (1 + H) / s.q
    raw = hazard_variation(Dual, s, K)
    assert raw.v == 1 - B + K * L == 1
    assert E7 == raw.dv
    assert Er == radial(s, K) - 1 / s.q
    print("IDENTITY PASS", label, "E7", float(E7), "Er", float(Er), flush=True)
    return s, B, L, K, E7, Er


def identities():
    Dual, Seller, ordered_tree, jet, radial = wave_modules()
    check_identity(CENTER[:7], CENTER[7], "CENTER",
                   Dual, Seller, ordered_tree, jet, radial)
    witness = tuple(Q(v, 10 ** 8) for v in (
        4760681, 5984306, 6920037, 7606151, 8134557, 8576518,
        8980633, 91667995))
    check_identity(witness[:7], witness[7], "witness",
                   Dual, Seller, ordered_tree, jet, radial)
    a = list(CENTER[:7])
    x = CENTER[7]
    a[0] += Q(1, 1000)
    a[6] -= Q(1, 2000)
    x -= Q(1, 1000)
    check_identity(a, x, "perturbed", Dual, Seller, ordered_tree, jet, radial)

    # Small rational point for the exact residual/F-gradient conversion.
    a = [Q(1, 10)] * 7
    x = Q(4, 5)
    s, B, L, K, E7, Er = check_identity(
        a, x, "conversion-point", Dual, Seller, ordered_tree, jet, radial)
    grads = []
    for j in (6, 7):
        v = [Dual(c, 1 if i == j else 0) for i, c in enumerate((*a, x))]
        grads.append(ratio(v[:7], v[7]).dv)
    assert E7 == -L * (1 + K) ** 2 * grads[0]
    assert Er == L * (1 + K) ** 2 * x / s.q * grads[1]
    print("IDENTITY PASS exact E7/F_a7 and Er/F_x conversion", flush=True)


# Exact endpoint-pair interval arithmetic for the scalar cover.
def iadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def isub(x, y):
    return x[0] - y[1], x[1] - y[0]


def imul(x, y):
    p = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(p), max(p)


def taylor(x, n=12):
    return sum((x ** i / factorial(i) for i in range(n + 1)), Q(0))


def exp_interval(a):
    """Rigorous exp enclosure on 0<=a<=2, using a geometric tail."""
    n = 12
    hi = a[1]
    assert 0 <= a[0] <= hi < n + 2
    tail = hi ** (n + 1) / factorial(n + 1) / (1 - hi / (n + 2))
    return taylor(a[0], n), taylor(hi, n) + tail


def scalar_reject(box):
    A, r = box
    E = exp_interval(A)
    R = iadd((Q(1), Q(1)), r)
    K = (K_STAR, K_STAR)
    # d>= (1+r)(exp(A)-1)-A and d<K*r<=K_STAR*r.
    activation = isub(isub(imul(R, isub(E, (Q(1), Q(1)))), A), imul(K, r))
    if activation[0] >= 0:
        return True
    # C<=(K G)<K_STAR*(A+A^2/4), while C>=(1+r)exp(A).
    G = iadd(A, imul((Q(1, 4), Q(1, 4)), imul(A, A)))
    clearance = isub(imul(R, E), imul(K, G))
    return clearance[0] >= 0


def scalar():
    # Analytic initial bounds A>1/4, A<7/4, r<11.
    f_endpoint = KAPPA * (Q(1, 4) + Q(1, 4) ** 2 / 4) - (1 + Q(1, 4))
    assert f_endpoint < 0
    assert taylor(Q(7, 4)) > 1 + K_STAR
    r_numerator = KAPPA * (Q(7, 4) + Q(7, 4) ** 2 / 4)
    assert 1 + r_numerator / (1 + Q(1, 4)) < 12
    print("SCALAR initial bounds PASS A>1/4, A<7/4, r<11", flush=True)

    candidate = (A_BOX, R_BOX)
    todo = [((Q(0), Q(2)), (Q(0), Q(16)))]
    visited = rejected = retained = 0
    unresolved = []
    start = time.time()
    while todo:
        box = todo.pop()
        visited += 1
        (al, ah), (rl, rh) = box
        if (al >= A_BOX[0] and ah <= A_BOX[1]
                and rl >= R_BOX[0] and rh <= R_BOX[1]):
            retained += 1
            continue
        if scalar_reject(box):
            rejected += 1
            continue
        widths = (ah - al, 2 * (rh - rl))
        if max(widths) < Q(1, 1000000):
            unresolved.append(box)
            continue
        if widths[0] >= widths[1]:
            mid = (al + ah) / 2
            todo.append(((al, mid), (rl, rh)))
            todo.append(((mid, ah), (rl, rh)))
        else:
            mid = (rl + rh) / 2
            todo.append(((al, ah), (rl, mid)))
            todo.append(((al, ah), (mid, rh)))
        if visited > 100000:
            raise RuntimeError("scalar pilot exceeded 100000 boxes")
    assert not unresolved, unresolved[:2]
    print("SCALAR PASS visited", visited, "rejected", rejected,
          "retained", retained, "unresolved", len(unresolved),
          "seconds", round(time.time() - start, 3), flush=True)
    print("SCALAR BOX A", A_BOX, "r", R_BOX, "x", X_BOX, flush=True)
    print("SCALAR q_min", Q_MIN, float(Q_MIN),
          "ai_upper", 1 - Q_MIN, float(1 - Q_MIN), flush=True)


def split_box(box):
    lo, hi = box
    widths = [hi[i] - lo[i] for i in range(8)]
    axis = max(range(8), key=lambda i: widths[i])
    mid = (lo[axis] + hi[axis]) / 2
    left_hi = list(hi)
    right_lo = list(lo)
    left_hi[axis] = mid
    right_lo[axis] = mid
    return (lo, tuple(left_hi)), (tuple(right_lo), hi)


def initial_grid(lo, hi):
    boxes = [(lo, hi)]
    for axis in range(8):
        boxes = [child for box in boxes for child in split_axis(box, axis)]
    return boxes


def split_axis(box, axis):
    lo, hi = box
    mid = (lo[axis] + hi[axis]) / 2
    left_hi = list(hi)
    right_lo = list(lo)
    left_hi[axis] = mid
    right_lo[axis] = mid
    return (lo, tuple(left_hi)), (tuple(right_lo), hi)


def box_volume(box):
    lo, hi = box
    return prod(hi[i] - lo[i] for i in range(8))


def box_width(box):
    lo, hi = box
    return max(hi[i] - lo[i] for i in range(8))


def shell(radius=Q(1, 200), max_evals=3000):
    """Depth-first value/stationarity pilot on a closed cube."""
    lo = tuple(c - radius for c in CENTER)
    hi = tuple(c + radius for c in CENTER)
    assert all(0 < v < 1 for v in lo + hi)
    todo = initial_grid(lo, hi)
    initial_volume = box_volume((lo, hi))
    counts = {k: 0 for k in
              ("value", "scale", "last", "other", "unresolved",
               "denominator", "unprocessed")}
    volumes = {k: Q(0) for k in ("value", "scale", "last", "other")}
    evals = 0
    unresolved = []
    start = time.time()
    while todo:
        if evals >= max_evals:
            counts["unprocessed"] = len(todo)
            unresolved.extend(todo)
            todo = []
            break
        box = todo.pop()
        lo, hi = box
        evals += 1
        try:
            R = eval_box(lo, hi)
        except ArithmeticError:
            counts["denominator"] += 1
            unresolved.append(box)
            continue
        if R.v.lo * TAU_STAR.denominator >= TAU_STAR.numerator * SCALE:
            counts["value"] += 1
            volumes["value"] += box_volume(box)
            continue
        signs = [g.lo > 0 or g.hi < 0 for g in R.g]
        if signs[7]:
            counts["scale"] += 1
            volumes["scale"] += box_volume(box)
            continue
        if signs[6]:
            counts["last"] += 1
            volumes["last"] += box_volume(box)
            continue
        if any(signs):
            counts["other"] += 1
            volumes["other"] += box_volume(box)
            continue
        if box_width(box) < Q(1, 1000000):
            counts["unresolved"] += 1
            unresolved.append(box)
            continue
        todo.extend(split_box(box))
    remaining = sum((box_volume(box) for box in unresolved), Q(0))
    assert sum(volumes.values(), remaining) == initial_volume
    print("SHELL radius", radius, "evals", evals, "counts", counts,
          "stored_unresolved", len(unresolved),
          "seconds", round(time.time() - start, 3), flush=True)
    print("SHELL VOLUME excluded", float((initial_volume - remaining) / initial_volume),
          "remaining", float(remaining / initial_volume),
          "by_gate", {k: float(v / initial_volume) for k, v in volumes.items()},
          flush=True)
    if unresolved:
        sample = unresolved[0]
        printable = tuple(tuple(float(v) for v in span) for span in sample)
        print("SHELL INCONCLUSIVE sample", printable, flush=True)
    else:
        print("SHELL PASS zero unresolved and zero unprocessed boxes", flush=True)
    return counts, unresolved


def eval_full(lo, hi, midpoint=False):
    if midpoint:
        mid = [(a + b) / 2 for a, b in zip(lo, hi)]
        lo = hi = mid
    v = [AD.var(i, I.bounds(lo[i], hi[i])) for i in range(8)]
    return ratio(v[:7], v[7])


def mean_gate(lo, hi):
    """Exclude stationarity by a midpoint gradient/Hessian mean value bound."""
    M = eval_full(lo, hi, midpoint=True)
    R = eval_full(lo, hi)
    radii = [(b - a) / 2 for a, b in zip(lo, hi)]
    for i in range(8):
        error = sum((Q(max(-R.H[i][j].lo, R.H[i][j].hi), SCALE) * radii[j]
                     for j in range(8)), Q(0))
        if Q(M.g[i].lo, SCALE) > error:
            return i + 1, "+"
        if Q(M.g[i].hi, SCALE) < -error:
            return i + 1, "-"
    return None


def mean():
    """Compare the mean-value gate with DIAG_BRIDGE's direct Taylor pilot."""
    from diag_bridge_pilot2 import try_bound
    counts = {"boxes": 0, "gate": 0, "direct_positive": 0, "helpful": 0}
    start = time.time()
    for axis in (6, 7):
        for radius in (Q(1, 1000), Q(1, 500), Q(1, 200)):
            for offset in (Q(1, 100), Q(-1, 100), Q(1, 50),
                           Q(-1, 50), Q(1, 20), Q(-1, 20)):
                lo = [c - radius for c in CENTER]
                hi = [c + radius for c in CENTER]
                lo[axis] += offset
                hi[axis] += offset
                gate = mean_gate(lo, hi)
                direct = try_bound(lo, hi, "taylor2c")
                direct_positive = direct is not None and direct > 0
                helpful = gate is not None and not direct_positive
                counts["boxes"] += 1
                counts["gate"] += gate is not None
                counts["direct_positive"] += direct_positive
                counts["helpful"] += helpful
                print("MEAN axis", axis + 1, "radius", radius,
                      "offset", float(offset), "gate", gate,
                      "direct", None if direct is None else float(direct),
                      "helpful", helpful, flush=True)
    print("MEAN SUMMARY", counts, "seconds", round(time.time() - start, 3),
          flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("identities", "scalar", "mean", "shell", "all"))
    parser.add_argument("--radius", type=Q, default=Q(1, 200))
    parser.add_argument("--max-evals", type=int, default=500)
    args = parser.parse_args()
    if args.mode in ("identities", "all"):
        identities()
    if args.mode in ("scalar", "all"):
        scalar()
    if args.mode in ("mean", "all"):
        mean()
    if args.mode in ("shell", "all"):
        shell(args.radius, args.max_evals)


if __name__ == "__main__":
    main()
