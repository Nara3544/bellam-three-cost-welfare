# LAMBDA_PAIR — rigorous Λ(u,v,r) bounds for the first-pair swap (FIRST_PAIR_WEIGHT §6)

**Status.** The proposed envelope
`Δh(t)/root_dec ≤ r·t·(r+u)(r+v)/((r+u-uv)(r+v-uv))` is **false**: it is
exactly equivalent to `Δh(t) ≤ t·Δh(1)`, and 6162 exact rational
counterexamples inside the D' parameter ranges are recorded (worst relative
violation 11.6×). A **rigorous replacement is certified**: on the closed D'
box `t ∈ [0,1]`, `u,v ∈ [3/125000, 3/10]`, `r ∈ [19/1000, 15/64]`,

```
Δh(t) ≤ (3/5) · t · root_dec        for all u > v, t ∈ (0,1]      (Λ = 3/5)
```

proved by polynomial clearing plus exact multivariate Bernstein
certification (6 leaves, depth 5, all leaf coefficients exact positive
Fractions). The near-diagonal limit of `Δh(t)/(t·root_dec)` is derived in
closed form; its maximum at the D' corner is `0.58099334…`, so **no constant
below 0.580993 can be valid on D'** and `3/5` is within 3.3% of the optimal
constant. No git or delegation was used; single core; standard library only;
all proof paths use exact `Fraction` arithmetic.

**Scope.** Same pair-level scope as [FIRST_PAIR_WEIGHT.md](FIRST_PAIR_WEIGHT.md):
first pair `u = al[0]`, `v = al[1]`, `r = (1-x)/x`, `t` the prefix gap
parameter, `root_dec = (u-v)uv/[r(r+u)(r+v)]`. This note answers §6
sub-problem 1 (bound Λ) and the near-diagonal anchor of §6.1; it does **not**
bound `S = sum_P w_P·t_P` (§6.2) and does **not** close the product
`Λ·S < 1` (§6.3) — see §6 below.

---

## 1. Exact cleared form (polynomial clearing)

Write `A = r+u`, `B = r+v`, `w = uv`. From the definitions in
[first_pair_weight.py](first_pair_weight.py) (`h_parts`), partial fractions in
`t` give

```
T1 = u(1-(1-v)t)/(r+u(1-v)t) = (r+u)/(r+u(1-v)t) - 1
T2 = v(1-t)/(r+u+vt)          = (r+u+v)/(r+u+vt) - 1
uvt/(r+u(1-vt))               = (r+u)/(r+u-uvt) - 1
```

hence `h(u,v,t) = T1 + T2·(r+u)/(r+u-uvt)` and, after swapping `u ↔ v` and
subtracting, the difference splits as `Δh(t) = P1(t) + (1-t)·P2(t)` where both
numerators **factor exactly**:

```
P1(t) = (u-v)·(t(r+w) - r) / D1(t),     D1(t) = (r+v(1-u)t)(r+u(1-v)t)
P2(t) = (u-v)·N2(t) / D2(t),
        N2(t) = AB(r+u+v) - AB·w·t + w²t²,
        D2(t) = (B+ut)(B-wt)(A+vt)(A-wt)
```

so with `M(t) := (t(r+w)-r)·D2(t) + (1-t)·N2(t)·D1(t)`,

```
Δh(t) = (u-v)·M(t) / (D1(t)·D2(t))                     (CLEARED-Δh)
```

`M(0) = -rABw` reproduces `Δh(0) = -root_dec`; `M(1) = w·D2(1)` reproduces
`Δh(1) = (u-v)w/((A-w)(B-w))`. For `u > v` and `t ∈ (0,1]` all clearing
factors are strictly positive on the D' box, so

```
Δh(t) ≤ Λ·t·root_dec
⟺  r·A·B·M(t) ≤ Λ·t·w·D1(t)·D2(t)
⟺  P_Λ(t,u,v,r) := Λ·t·w·D1·D2 - r·A·B·M ≥ 0          (CLEARED-P)
```

`P_Λ` is a polynomial of degree ≤ 7 in each of `(t,u,v,r)` (237 terms).
Every identity above is verified **exactly** against
`first_pair_weight.delta_h` / `root_decrease` at 400 random exact points
(`lambda_pair_poly.py verify`), including `P_Λ = w·t·D1·D2·(Λ - R)` with
`R = Δh(t)/(t·root_dec)`.

## 2. The proposed envelope is false (exact refutation)

Since `Δh(1) = (u-v)w/((A-w)(B-w))` and `root_dec = (u-v)w/(rAB)`,

```
root_dec · r·t·A·B/((A-w)(B-w))  =  t · Δh(1)          (exact identity)
```

so the proposal is exactly `Δh(t) ≤ t·Δh(1)` on `(0,1]` — i.e. it claims
`Δh(t)/t` is maximized at `t = 1`. FIRST_PAIR_WEIGHT §4 already describes
`Δh` as reaching "a positive maximum at intermediate `t`" and returning to
`Δh(1)`; whenever that interior max exceeds `Δh(1)` the proposal fails, and
it does throughout D'.

[lambda_pair_refute.py](lambda_pair_refute.py) finds **6162 exact rational
counterexamples** with `u,v,r` inside the D' ranges; worst records (all
exact `Fraction`, cleared polynomial of the proposal strictly negative):

| u | v | r | t | Δh(t) | t·Δh(1) | R = Δh/(t·root_dec) | proposed Λ = R(1) |
|---|---|---|---|---|---|---|---|
| 29/100 | 1/4 | 19001/1000000 | 1/5 | 0.15714 | 0.012480 | 0.4279 | 0.0340 |
| 29/100 | 1/5 | 19001/1000000 | 1/5 | 0.30352 | 0.025834 | 0.3738 | 0.0318 |
| 1/4 | 1/5 | 19001/1000000 | 1/4 | 0.19080 | 0.016887 | 0.3417 | 0.0302 |

The worst triple `(u,v,r) = (29/100, 1/4, 19001/1000000)` is realized in a
full `in_domain` D' configuration `al = [29/100, 1/4, 1/25, 1/25, 1/25, 1/25,
1/25]`, `x = 1000000/1019001`. Full records:
[lambda_pair_refute.json](lambda_pair_refute.json). The failure is worst at
small `r` (where the proposed `Λ = R(1) ∝ r` collapses while
`max_t R` stays ≈ 0.4) and near the diagonal.

## 3. Certified envelope Λ = 3/5 (exact multivariate Bernstein)

**Theorem (certified).** On the closed box
`t ∈ [0,1]`, `u,v ∈ [3/125000, 3/10]`, `r ∈ [19/1000, 15/64]` (which contains
the D' projection of the pair parameters), `P_{3/5} ≥ 0` everywhere;
consequently for all `u > v` in these ranges and all `t ∈ (0,1]`,

```
Δh(t) ≤ (3/5)·t·root_dec,   i.e.  max_t Δh(t)/(t·root_dec) ≤ 3/5.
```

**Method** (conventions of [BERNSTEIN_AXIS.md](BERNSTEIN_AXIS.md)): substitute
the box affinely into `[0,1]⁴`, convert power basis to Bernstein basis
axis-wise with exact weights `binom(k,j)/binom(d,j)` (identity
`x^j = Σ_{k≥j} binom(k,j)/binom(d,j)·B_k^d(x)`), then de Casteljau-subdivide
at midpoints (round-robin over axes) until every leaf's Bernstein
coefficients are all `≥ 0`. All arithmetic is exact `Fraction`; the engine
asserts (a) exact agreement of Bernstein and power evaluation at 200 exact
box points, (b) exact tiling of `[0,1]⁴` by the leaf boxes.

**Result** ([lambda_pair_certify.json](lambda_pair_certify.json)):

| Λ | leaves | max depth | min leaf Bernstein coefficient | time |
|---|---|---|---|---|
| 3/5 | 6 | 5 | exact positive Fraction (≈7.1e-21) | 0.5 s |
| 2/3 | 6 | 5 | exact positive Fraction (≈8.2e-21) | 0.5 s |

Independent exact sampled checks: 3000 random exact box points give
`P_Λ ≥ 0`; ~1000 random exact `(u>v, r, t)` points give
`Δh(t) ≤ Λ·t·root_dec` directly against `first_pair_weight.delta_h`.

The floor `u,v ≥ 3/125000` (the DIAG_NEAR_FACE §9 floor, part of D') makes
`P_Λ` strictly positive on the compact box, which is what guarantees the
subdivision terminates; the certificate covers the closed box, hence a
fortiori the open D'.

## 4. Near-diagonal limit (FIRST_PAIR_WEIGHT §6.1 anchor)

`R(t;u,v,r) = Δh(t)/(t·root_dec)` is symmetric in `(u,v)`. From (CLEARED-Δh),
the limit `u → v = c` exists in closed form: with `C = r+c`,

```
dDelta(t;c,r) := lim_{u→c} Δh(t;u,c,r)/(u-c)
  = [t(r+c²)-r]/(r+c(1-c)t)²
    + (1-t)·[C²(r+2c) - C²c²t + c⁴t²] / [(C+ct)²(C-c²t)²]
L(t;c,r) := lim_{u→c} R(t;u,c,r) = r·C²/(c²·t) · dDelta(t;c,r)
```

[lambda_pair_diaglimit.py](lambda_pair_diaglimit.py) verifies
`R(c+ε,c,r,t) - L(t;c,r) → 0` exactly for `ε = 10^-2…10^-7` (differences
shrink by ~10× per step) and computes exact grid maxima of `L` over `t`:

| c | r | max_t L | argmax t |
|---|---|---|---|
| 3/10 | 15/64 | **0.580993** | 0.539 |
| 29/100 | 15/64 | 0.568590 | 0.5425 |
| 3/10 | 1/5 | 0.555521 | 0.5145 |
| 3/10 | 19001/1000000 | 0.495553 | 0.18 |

At the D' corner `c = 3/10`, `r = 15/64` a 20000-point exact `t`-grid gives
`max L = 1439899923248346339620919400146484375/2478341534965738247357488184084748288
= 0.58099334…` at `t = 10777/20000`, while `R(1) = 0.338926` there (ratio
1.714). Since near-diagonal D' configurations approach this corner,
**any constant envelope valid on all of D' must be ≥ 0.580993**; the
certified `3/5` is within 3.3% of optimal among constants, and the proposed
`R(1)`-type envelope underestimates `max_t R` by up to 12.6× (Section 2).

## 5. Unproven conjecture (future adaptive envelope)

In 20000 random float tests (not a proof), `R(t;u,v,r) ≤ max(L(t;u,r),
L(t;v,r))` held pointwise in `t` (worst margin 5e-7, attained near the
diagonal). If proved, it would give the adaptive envelope
`Λ(u,v,r) = max(Λd(u,r), Λd(v,r))` with `Λd(c,r) = max_t L(t;c,r)`, which is
small exactly where `S` is large — the anti-correlation §6.3 needs. The
pointwise domination by `L(t;max(u,v),r)` alone is **false** (counterexamples
found), so any proof must use both endpoints.

## 6. What remains open (gaps, stated explicitly)

* **§6.2 (bound S) and §6.3 (combine) are not addressed.** With the constant
  `Λ = 3/5` and `sum_P w_P·t_P` up to ≈ 4.3 (FIRST_PAIR_WEIGHT §4.1), the
  product can exceed 1; closing SWAP-H at m=0 still needs an `S` bound and
  likely an `r`-adaptive `Λ` (Section 5).
* The refutation in Section 2 kills the proposal as a **universal** analytic
  envelope in `t ∈ (0,1]`. A variant restricted to realizable prefix values
  `t_P` is not analyzed here (and is unnecessary given Section 3).
* The certificate is one-sided (`Δh ≤ Λ·t·root_dec` for `u > v`); no lower
  bound on `Δh` is claimed or needed by the §4 strategy.
* Section 5's conjecture is empirical only.

## 7. Exact replay

From this directory, single core, standard library only, assertions enabled
(scripts raise if `-O` strips them):

```sh
python3 -B -u lambda_pair_poly.py verify                 # exact identities (~25 s)
python3 -B -u lambda_pair_poly.py certify --lam 3/5,2/3 \
    --out lambda_pair_certify.json                        # Bernstein certificate (~1 s)
python3 -B -u lambda_pair_refute.py refute lambda_pair_refute.json
python3 -B -u lambda_pair_diaglimit.py limit lambda_pair_diaglimit.json
```

Together with the FIRST_PAIR_WEIGHT replays
(`python3 -B -u first_pair_weight.py decompose|root|search|bound`) these
reproduce every claim above. Floats appear only in printed diagnostics and
`*_float` JSON fields; every proof path (identities, counterexamples,
Bernstein coefficients, tiling, limit checks) is exact `Fraction`.

## 8. Objections

By file and equation; each is answered with a proof, a reproducible test, or
an explicit gap.

1. **"Bernstein coefficients ≥ 0 is only sufficient, not necessary — the
   certificate could miss a negative region."** (lambda_pair_poly.py,
   `certify_box`.) Answer: sufficiency is all that is used — on a leaf box,
   `P = Σ b_α B_α` with `B_α ≥ 0` and `Σ B_α = 1`, so all `b_α ≥ 0` implies
   `P ≥ 0` there; the engine asserts exact tiling of `[0,1]⁴` by leaves and
   exact Bernstein/power agreement at 200 exact points (`verify` mode), so
   the leaf decomposition is exact, not approximate.
2. **"The clearing in (CLEARED-P) divides by `(u-v)` and multiplies by
   `D1·D2·rAB`; a sign slip would invalidate everything."**
   (lambda_pair_poly.py, `build_P`.) Answer: on the box `r ≥ 19/1000 > 0`,
   `A,B > 0`, `D1,D2 > 0` (each factor is `r + nonnegative` since `u,v < 1`),
   `w > 0` (floor), and `u-v > 0` by hypothesis; the equivalence
   `P_Λ = w·t·D1·D2·(Λ - R)` is verified exactly at 400 random points against
   `first_pair_weight.delta_h`.
3. **"The refutation's `t = 1/5` may not occur as a prefix `t_P` in a real
   tree, so it does not refute the bound strategy."** (lambda_pair_refute.py.)
   Answer: the proposal was stated as a universal envelope in `t ∈ (0,1]`;
   one exact point refutes a universal claim. Whether a `t_P`-restricted
   variant survives is an explicit gap (Section 6); the certified `Λ = 3/5`
   covers all `t` regardless.
4. **"The box ignores the D' constraint `A = Σa_i ∈ [177/512, 403/512]`.**
   Answer: for the pair projection it is non-binding — `u+v ≤ 3/5 < 403/512 -
   5·(3/125000)` and the lower `A` bound can always be met by the other five
   hazards — so the certified box contains the D' projection and the theorem
   is stronger than required.
5. **"A constant Λ = 3/5 destroys the anti-correlation with `S` that made the
   proposed `R(1)` attractive at small `r`."** Answer: correct, and it is why
   §6.3 stays open (Section 6). Section 4 shows no constant below 0.580993 can
   work and that `R(1) → 0` as `r → 0` while `max_t R ≈ 0.5` near the
   diagonal, so no envelope of the form `κ·R(1)` with constant `κ` can be
   valid; an adaptive `Λ(u,v,r)` (Section 5 conjecture) is the identified
   route.
6. **"The minimum leaf coefficient ≈ 7e-21 is numerically zero; its sign could
   be a rounding artifact."** Answer: it is an exact positive `Fraction`
   (full numerator/denominator recorded per leaf in
   [lambda_pair_certify.json](lambda_pair_certify.json)); no float enters any
   comparison.
7. **"Floats in the exploration (sup scans, conjecture tests) undermine
   rigor."** Answer: those scans are diagnostics only and are not cited as
   proof; every stated theorem rests on the exact replays of Section 7. The
   Section 5 conjecture is explicitly labeled unproven.

## 9. Files

| File | Role |
|---|---|
| [LAMBDA_PAIR.md](LAMBDA_PAIR.md) | This note |
| [lambda_pair_poly.py](lambda_pair_poly.py) | Exact CAS, cleared forms, Bernstein engine, `verify`/`certify` modes |
| [lambda_pair_certify.json](lambda_pair_certify.json) | Certified leaf records for Λ = 3/5, 2/3 |
| [lambda_pair_refute.py](lambda_pair_refute.py) | Exact refutation of the proposed envelope |
| [lambda_pair_refute.json](lambda_pair_refute.json) | 12 worst exact counterexample records |
| [lambda_pair_diaglimit.py](lambda_pair_diaglimit.py) | Near-diagonal limit L(t;c,r), exact verification and grid maxima |
| [lambda_pair_diaglimit.json](lambda_pair_diaglimit.json) | Limit checks, grid maxima, corner value |
