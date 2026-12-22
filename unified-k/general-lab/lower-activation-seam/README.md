# Lower-activation seam: the [30,32] r=0 leaf is a relaxed boundary

## Verdict

The unresolved leaf at `(p,k,r,L) = (20961800435, 431128679, 0, 388398758)/1e9`
in the `[30,32]` band of the 98--109 startup integral is **not a physical
configuration**.  The coordinate `r = p/q - 1 = P(1)/P_0(1) - 1` is **strictly
positive** for any actual startup hole `[1,d)` with `L = d-1 > 0`, because the
hole definition `P > P_0` on `[1,d)` forces `P(1) > P_0(1)`.  The value `r=0`
only appears because the checker's box domain covers the closed rectangle
`[0,4.1]` for `r`; it is a **relaxed boundary**, not a physically achievable
point.

A directed exclusion test confirms this: imposing a floor `r >= r_min` on the
root box lets the full `[30,32]` band pass for every `r_min >= 0.005` tested
(down from the unresolved `r_min = 0`).  The obstruction is isolated to the
non-physical `r=0` boundary.

The **exact residual obstruction** is the Jensen/concavity step in
[STARTUP.md](../../../continuous/global/STARTUP.md) section 3: the cell
integration bounds the weighted mean of the concave integrand
`Phi(g,d) = beta*d*g/(d+g) - m_0*g/(p-g)` by `Phi(mean_g, mean_d)`, which is
achieved when `g` is constant at its weighted mean within each cell.  A
physical `g = P - P_0` cannot be constant: it must satisfy the hole dynamics
`g(1) = pr/(1+r)`, `g(d) = 0`, and `g' <= 1` (from `P` 1-Lipschitz and
`P_0' >= -1`).  At `r=0` the physical `g` starts at `g(1)=0`, but the
checker's achieving `g` sits at the cell cap `~s_mid > 0` away from the left
endpoint.  This relaxation overestimates the true supremum and prevents the
strict inequality (12) of BRIDGE.md from being proved at `r=0`.

All new files are confined to this directory.  No inherited source or
certificate was edited, and no git operation or delegation was used.

## 1. Why r=0 is not physical

### 1.1 The parameterization

BRIDGE.md section 5 parameterizes a startup hole `[1,d)` by

```text
 L = d-1 > 0,  k = G(1)/p,  q = P_0(1) > 0,  r = p/q - 1 > 0,
 J = pk - L = S - d - p,  S = 1 + p(1+k),
```

where `p = P(1)`, `P(z) = max_{u in [z,S]} P_0(u)` is the suffix maximum of
`P_0(z) = Y(z)/x(z)`, and `Y(z) = integral_z^S x`, `x(z) = 1/F(r(z))`.

### 1.2 Strict positivity of r

**Proposition.** For any actual startup hole `[1,d)` with `L = d-1 > 0`,
`r > 0` strictly.

**Proof.** The hole is the set `{P > P_0}`.  Since `1 in [1,d)`, we have
`P(1) > P_0(1)`, i.e. `p > q`.  Therefore `r = p/q - 1 > 0`.  Moreover `P` is
constant on the hole (LEVEL.md: "P is constant between contacts") and `d` is
a right contact, so `p = P(1) = P(d) = P_0(d) > P_0(1) = q`.  At `r=0` we
would have `P(1) = P_0(1)`, making level 1 a contact point, which contradicts
the existence of a startup hole beginning at level 1 with `L > 0`.  QED.

### 1.3 Why the checker includes r=0

STARTUP.md section 1 states the domain as the closed rectangle
`[0.8,43] x [0.24,1.63] x [0,4.1] x [0,20]` "with `r,L>0`."  The necessary
conditions (10) of BRIDGE.md,

```text
 (1+r)e^k + p(e^k-1-k) <= 1+A,    p(Ak-1) >= (1+A)(1+L),
```

are derived from non-strict inequalities (`H >= (1+1/q)Y(1)`,
`Y(1) >= pe^k`, `J >= H/(A+1)`) that remain valid at `r=0`.  The box
subdivision therefore covers the closed rectangle, and the fast acceptances
are noted to be "valid even if a tested box contains a zero boundary"
(STARTUP.md section 2).  The price of this relaxation is that the integral
inequality (12) must be proved at non-physical boundary points where the term
`mu*e^k*r` vanishes.

### 1.4 No positive lower bound on r from geometry alone

We checked whether the hole dynamics force `r >= r_min > 0`.  They do not.
Writing `g(z) = P(z) - P_0(z)`, we have `g(1) = p - q = pr/(1+r)` and
`g(d) = 0`.  The constraints `0 <= g(1+s) <= pr/(1+r) + s` (BRIDGE.md eq. 5)
and `g' <= 1` (from `P` 1-Lipschitz, `P_0' >= -1`) permit `g(1)` -- hence `r`
-- to be arbitrarily small: `g` can drop from `g(1)` to `0` arbitrarily fast
because `g' = 1 + Yx'/x^2` has no lower bound (`x' <= 0` can be arbitrarily
negative).  No positive lower bound on `r` is derivable from the geometric
constraints alone.

## 2. Empirical threshold and directed exclusion

### 2.1 Pointwise threshold at the leaf

Replicating the generated `verify_98` integral test in exact Python
fixed-point arithmetic at the leaf coordinates (tight box, band `[30,32]`
price 0.87, error from the `Shi==32` steps), the integral sum/rhs ratio as a
function of `r` is:

| r | sum/rhs (N=2048) | passes? |
|---:|---:|:---:|
| 0 | 1.3300 | no |
| 0.01 | 1.0003 | no |
| 0.01628 | 1.0000 | boundary |
| 0.02 | 0.9574 | yes |
| 0.05 | 0.8693 | yes |
| 0.10 | 0.6629 | yes |

The pointwise threshold is `r* ~ 0.01628`.

### 2.2 Full-band directed exclusion

Patching the generated C++ source to change only the root box's `r` lower
bound from `0` to `r_min` (subdivision never decreases lower bounds, so all
descendant boxes inherit `r >= r_min`; the existing `if(r>R)return true;`
after the `R` update handles boxes where domain constraints push `R` below
`r_min`):

| r_min | result | boxes | cells | depth | time |
|---:|:---:|---:|---:|---:|---:|
| 0 | **FAIL** (unresolved) | 1399141 | 34291988 | 68 | 25.5s |
| 0.001 | timeout (90s) | -- | -- | -- | -- |
| 0.005 | PASS | 2370087 | 64216501 | 50 | 44.6s |
| 0.010 | PASS | 672781 | 13562089 | 46 | 10.3s |
| 0.012 | PASS | 468585 | 8413050 | 45 | 6.8s |
| 0.014 | PASS | 345027 | 5676786 | 44 | 4.7s |
| 0.015 | PASS | 299633 | 4762136 | 43 | 4.1s |
| 0.016 | PASS | 261587 | 4032575 | 42 | 3.5s |
| 0.017 | PASS | 229869 | 3444013 | 42 | 3.1s |
| 0.020 | PASS | 164155 | 2315406 | 41 | 2.2s |

The band-level threshold lies between `r_min = 0` (fail) and `r_min = 0.005`
(pass).  The box count grows rapidly as `r_min -> 0`, consistent with the
obstruction being concentrated at the `r=0` boundary.

These are **diagnostic** runs, not certificates: `r_min` is not derived from
the physics.  They demonstrate that the obstruction is isolated to the
non-physical `r=0` boundary and that a directed exclusion in the `r`
direction closes the seam.

### 2.3 The achieving g at r=0

At `r=0` the `optimize()` function selects the **endpoint** case
(`g* = cap`) in every quadrature cell.  The cap is
`del + L*(2i+1)/(2N)`; at `r=R=0`, `del=0`, so `cap ~ L*(2i+1)/(2N) ~ s_mid`
(the cell midpoint).  The achieving `g` is therefore constant at `~s_mid`
within each cell -- the Jensen equality case.

A physical `g` at `r=0` must satisfy `g(1) = pr/(1+r) = 0` and
`g(1+s) <= s` (BRIDGE.md eq. 5 with `q=p`).  The checker's achieving `g` at
`s_mid > 0` for cells away from the left endpoint exceeds what a physical `g`
starting at `0` with `g' <= 1` can reach at the cell midpoint:
`g(s_mid) <= g(1) + s_mid = s_mid`.  The cap `~s_mid` is exactly this bound,
so the cap itself is tight; the looseness is in the **Jensen step** that
allows `g` to sit at its weighted mean (the cap) throughout the cell, rather
than varying according to the hole dynamics.

## 3. The exact residual obstruction

### 3.1 Statement

The inequality needing improvement is the **cell-level Jensen bound** in
STARTUP.md section 3.  Specifically, the step:

> "The function Phi is jointly concave in (g,d)... Hence Jensen's inequality
> with the normalized weight W bounds the integral by using the **weighted
> means** of g,d."

This bounds the cell integral of `Phi(g,d)` by `Phi(mean_g, mean_d)` times the
cell mass.  Equality in Jensen for a strictly concave function requires `g`
(and `d`) to be constant almost everywhere on the cell.  A physical
`g = P - P_0` on a startup hole cannot be constant on any interval: it must
decrease from `g(1) = pr/(1+r)` to `g(d) = 0` over `[1,d]`, with `g'`
determined by the seller's inverse-slope derivative `x'`.

### 3.2 Why this matters at r=0

At `r=0`:

1. The RHS term `mu*e^k*r` vanishes, removing the slack that helps at
   `r > 0`.
2. The physical `g` starts at `g(1) = 0`, so `g` is small near the left
   endpoint.  But the Jensen bound allows `g` to jump immediately to its
   weighted mean (`~s_mid`) within each cell.
3. The integrand `Phi(g,d)` is increasing in `g` at the leaf parameters (the
   coefficient `D*J/(1+q) - mu*e^k*(1+1/q)/p` is positive at `s=0`), so
   overestimating `g` overestimates the integral.

The combination makes the checker's upper bound on the integral strictly
larger than the true physical supremum at `r=0`, and the gap is large enough
that the strict inequality (12) cannot be proved.

### 3.3 What improvement would close the seam

Any of the following would suffice:

**(a) A positive lower bound on r from additional physics.**  If some
constraint not yet captured in the checker forces `r >= r_min > 0` (with
`r_min` above the band-level threshold, empirically `~0.005`), the seam
closes immediately.  We showed the geometric constraints alone do not provide
this; a new ingredient (e.g. a quantitative strictness from the adverse-tie
or attainment hypotheses) would be needed.

**(b) A variation-aware cell bound.**  Replace the constant-`g` Jensen bound
with one that accounts for the maximum variation of `g` within each cell,
using `g' <= 1` and the endpoint values `g(1) = pr/(1+r)`, `g(d) = 0`.  For a
concave `Phi`, the integral over a cell is maximized by an extremal `g` that
saturation the derivative bound; bounding this extremal integral instead of
the constant-`g` value would tighten the estimate.

**(c) A joint bound coupling r to the integral.**  Equation (9) of BRIDGE.md
gives `Delta >= e^k [r + (1+1/q) integral g/(p-g)]`.  Combined with the
upper bound on `Delta` from equation (4) and the chord-witness odds cap
(`K_k < A_lo + 181/5000` for `k >= 100`), this could yield a direct
lower bound on `r` in terms of the other leaf coordinates.  We did not find
such a bound; the direction of the inequalities gives an upper bound on `r`
(`r <= Delta/e^k`), not a lower bound.

## 4. Role of the tighter witness delta=181/5000

The tighter certified `k >= 100` witness (`m=99`, `delta=181/5000`, replayed
excess 13667474 trillionths) gives `K_k < A_lo + 181/5000 = 4.074078...` for
all `k >= 100`, with cap margin `163/40 - (A_hi + 181/5000) =
14191/15507500 > 0`.  The cap `A = 4.075` used by `verify_98.py` remains
valid.

We checked whether tightening the cap `A` from `4.075` toward
`A_hi + 181/5000 ~ 4.074085` would help exclude the leaf.  It does not
materially: the constraint `(1+r)e^k + p(e^k-1-k) <= 1+A` has slack
`~1.26` at the leaf, so a cap reduction of `~0.001` changes the `R` upper
bound by `~0.0006` -- far too small to affect the threshold.  The tighter
witness is necessary for the odds-interval certification (README section 2 of
`lower-activation`) but does not by itself close the integral seam.

## 5. Reproduction

```sh
cd unified-k/general-lab/lower-activation-seam

# Pointwise threshold and achieving-g analysis (exact Python fixed-point)
python3 -B explore_r_direction.py     # r-sweep at the leaf
python3 -B refine_threshold.py        # binary search + cell diagnostics

# Full-band directed exclusion (C++, patched root box r floor)
python3 -B directed_exclusion.py --r-min 17000000 --timeout 60   # PASS
python3 -B directed_exclusion.py --r-min 0 --timeout 60          # FAIL (unresolved)

# Exact rational checks (chord witness, cap margins, threshold arithmetic)
python3 -B verify_seam.py
```

## 6. Files

- [README.md](README.md) -- this note.
- [verify_seam.py](verify_seam.py) -- exact rational verification of the
  chord witness, cap margins, and the analytical claims in section 1.
- [explore_r_direction.py](explore_r_direction.py) -- replicates the generated
  `verify_98` integral test in Python fixed-point; sweeps `r` at the leaf.
- [refine_threshold.py](refine_threshold.py) -- binary-searches the pointwise
  threshold `r*` and dumps per-cell achieving-`g` diagnostics at `r=0`.
- [directed_exclusion.py](directed_exclusion.py) -- patches the generated C++
  source to impose a root-box `r` floor and runs the full `[30,32]` band.
- [generated_source.cpp](generated_source.cpp) -- the unmodified generated
  `verify_98` C++ source (reference copy; not executed directly).
