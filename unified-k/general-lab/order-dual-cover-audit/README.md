# Adversarial audit of order-dual-cover/README.md

**Scope.** Independent audit of the claim that a nine-cost attaining seller cannot
have exactly two inactive positive ranks (k=9, j=2, T=448146/100000). Chain:
self-bound (3) -> order-dual §2 -> order-dual-cover §1-2. All derivations below
are my own; no repo code was imported.

## Verdict summary

| # | Question | Verdict |
|---|---|---|
| 1 | Admissible-set conditions follow; exclusion logic valid | PROVED |
| 2 | Root box is a superset of the admissible set | PROVED |
| 3 | S_i AM-GM bound, coefficient sign, m = m_low + μ, R(o) | PROVED |
| 4 | Interpolation Lemma | PROVED |
| 5 | g ≤ 0 on every cell (DP correctness) | PROVED (with caveats) |
| 6 | 32-corner max, −νR convexity, corner admissibility | PROVED |
| 7 | Silently used hypotheses | PROVED (none critical) |

**Most serious problem found:** none that invalidates the claim. The mathematical
chain is sound. Two minor issues: (a) the README's proof sketches are extremely
terse and omit the induction details for the Lemma and the Jensen step for
−νR; (b) the cover is conditional on inherited inputs (block alignment, low-cost
AM-GM bound, attainment with high equality) that are themselves not proved in
this directory.

---

## Q1: PROVED — conditions follow, exclusion logic valid

**Conditions in order-dual-cover §1 vs self-bound §3.** All six follow:

1. `q(1−ω) > 69/200`: f₀ = q(1−w/b) with b ≤ s, so w/b ≥ w/s and
   1−w/b ≤ 1−w/s = 1−ω. Thus f₀ ≤ q(1−ω), and f₀ > 69/200 implies
   q(1−ω) > 69/200. (Weaker condition — correct direction for a cover.)
2. `m < Ts(1−ω) = T(s−w)`: m′ < T(1−w/b)c_j ≤ T(1−w/b)b = T(b−w) ≤ T(s−w),
   using c_j ≤ b (block alignment) and b ≤ s.
3. `1/q ≥ (T+1)/T`: direct from C ≥ (T+1)/T.
4. `1/q ≤ (T+1)R`: direct from C ≤ (T+1)ΣW.
5. `θ²Ts(1−ω) ≥ m` (i.e. t ≤ T(s−w)/m): t ≤ T·A·c_j/m ≤ T·A·s/m = T(s−w)/m
   since c_j ≤ s and A = 1−w/s.
6. `μ ≥ 0`: AM-GM gives R ≤ (1−s)N(1−q^{1/N}), so
   m = 1/q−1−R+w ≥ 1/q−1+w−(1−s)N(1−q^{1/N}) = m_low.

**Exclusion logic.** self-bound §2 gives
S_high(K) + (T−K)qΣW_i ≤ max_t RHS(3). If RHS < 1 and K < T, then since
(T−K)qΣW_i > 0 for an attaining seller, S_high(K) < 1, contradicting attainment.
The relaxations (b→s, S_i→σ_i, m via multiplier ν) all enlarge the set or
increase F, so a cover on the relaxed set implies the result on the actual set.

## Q2: PROVED — root box is a superset

| coord | box | derived bound | ok? |
|---|---|---|---|
| s | [.005, 1] | s > f_min/T > 0.0055 (self-bound-dp §3.3) | yes |
| ω | [0, .59] | q(1−ω) > 0.345, q ≤ T/(T+1) ≈ 0.81757 → ω < 0.5783 | yes |
| λ | [.2, 1.07] | q ∈ [0.345, 0.81757] → λ ∈ [0.2014, 1.0642] | yes |
| μ | [0, 4.5] | m < T = 4.48146, m_low > 0.025 → μ < 4.456 | yes |
| θ | [0, 1] | t ≥ 1 → θ = t^{−1/2} ∈ (0,1] | yes |

Numerical check: 10,000 random admissible points, 0 outside the root box.

## Q3: PROVED

- **S_i ≤ (1−s)(i−1)(1−P_{i−1}^{1/(i−1)})**: S_i = Σ_{l<i} a_l Y_l ≤ Y_1 Σ a_l.
  AM-GM on i−1 numbers: Π(1−a_l) = P_{i−1} implies Σ a_l ≤ (i−1)(1−P_{i−1}^{1/(i−1)}).
  (The cover.cpp code uses 0-indexed `i` where the README uses 1-indexed `i−1`;
  they match. Verified: for 0-indexed stage i, S = (1−s)·i·(1−P_i^{1/i}), which
  is the AM-GM bound for i terms.)
- **Coefficient sign**: S_i enters F as q·a_i·Y_i·T·S_i/(U_i−w). All factors
  positive (q>0, a_i>0, Y_i>0, T>0, U_i−w ≥ s−w > 0). Replacing S_i by a larger
  value increases F — valid for an upper bound.
- **m = m_low + μ, μ ≥ 0**: from AM-GM, R ≤ (1−s)N(1−q^{1/N}), so
  m = 1/q−1−R+w ≥ m_low.
- **R(o) = (1−s)N(1−e^{−λ/N}) − μ**:
  R(o) = 1/q−1+w−m = 1/q−1+w−(m_low+μ)
       = (1−s)N(1−q^{1/N}) − μ = (1−s)N(1−e^{−λ/N}) − μ. Algebra checks.

## Q4: PROVED — interpolation Lemma

**Claim.** On a product cell Q with side lengths h_k, for C² f:
f ≤ (multilinear interpolant of vertex values) + Σ_k (h_k²/8) sup_Q(−∂_k²f)_+.

**Own proof.** Induction on coordinates. Base case (1D): for g on [a,b], h=b−a,
the error g(x) − L(x) = ½g″(ξ)(x−a)(x−b) for some ξ (Taylor with Lagrange
remainder). Since (x−a)(x−b) ≥ −h²/4, we get g(x) − L(x) ≤ (h²/8)sup(−g″)_+.

Inductive step: after processing coordinates 1..k, the partial interpolant I_k
is a convex combination of functions of the remaining coordinates. Applying the
1D bound in coordinate k+1 to I_k: the second derivative ∂²_{k+1}I_k is the same
convex combination of ∂²_{k+1}f evaluated at vertices of the processed
coordinates. Hence sup(−∂²_{k+1}I_k)_+ ≤ sup_Q(−∂²_{k+1}f)_+, and the remainder
accumulates correctly. After all d coordinates the bound holds.

The README's proof sketch ("interpolation is an average, so it preserves the
later one-variable bounds") is correct but omits these details.

**Numerical check.** Tested on the actual reward function ρ_i over 5 outer boxes,
10 random cells each, 200 points per cell: 0 violations, worst slack +9.0e−05.

## Q5: PROVED (with caveats) — g ≤ 0 on every cell

- **Second derivatives**: V is multilinear in each coordinate separately, so
  ∂_k²V = 0 for pure second derivatives. Thus −∂_k²g = −∂_k²ρ_i. Correct.
- **At vertices**: V_i^c(π,C) ≥ ρ_i + e_i + V_{i+1}^c by the DP max definition,
  so g ≤ −e_i at grid nodes. Correct.
- **Lemma application**: g ≤ (interpolant of vertex g) + remainder. The
  interpolant is a convex combination of vertex values, each ≤ −e_i(vertex).
  Since e_i(node) ≥ remainder of every adjacent cell, at each vertex
  −e_i + remainder ≤ 0, so g ≤ 0 on the cell. Correct.
- **Monotonicity in C**: V_i(π,C) = max_{η≤C}[...]; the feasible set expands
  with C, so V_i is nondecreasing in C. For fixed η, g = ρ_i + V_{i+1} − V_i(π,C)
  is maximized at the smallest C, which is C = η. **Evaluating at C = η is
  sufficient.** Correct.
- **Transitions one step below π**: covers cells intersecting the feasible
  region π′ ≥ π. The discrete grid may place the actual π′ between nodes; allowing
  one step below ensures all intersecting cells are covered. Correct.
- **Terminal π′=1, first stage π=0, η=1**: P_N = q is fixed so π_N = 1; P_0 = 1
  so π_0 = 0; Y_1 = 1−s so η_1 = 1. Correct boundary conditions.

**Caveats.** (a) The multilinear extension in the outer coordinates o means
V_i(o,π,C) for non-corner o is an interpolant of corner values; the Lemma must
be applied in all coordinates jointly (outer + path). The README does not spell
this out. (b) The remainder e_i must be computed with rigorous interval
arithmetic; the code does this via interval jets, which I did not independently
verify line-by-line.

**Numerical check.** Built my own node DP with e_i set to 1.5× the estimated
cell remainder (finite differences). On 5 boxes × 2000 random points: 0
violations of g ≤ 0. Without padding, g can be positive at interior points (as
expected — the remainder is necessary).

## Q6: PROVED — 32-corner max, −νR convexity

- **W(o)** = V_1(o, 0, 1) is the multilinear interpolant of corner values W^c
  (since π=0, C=1 are grid nodes). So W(o) = Σ_c w_c(o) W^c with w_c ≥ 0,
  Σ w_c = 1.
- **−νR(o)** = −ν(1−s)N(1−e^{−λ/N}) + νμ. Second derivative in λ:
  ν(1−s)/N · e^{−λ/N} ≥ 0 for ν ≥ 0. So −νR is convex in λ, linear in s and μ,
  independent of ω and θ.
- **Jensen step**: for a function convex in each coordinate, the multilinear
  interpolant is an upper bound: −νR(o) ≤ Σ_c w_c(o)(−νR(c)). (For convex g on
  [a,b], g(x) ≤ linear interpolant; apply coordinate by coordinate.)
- **Conclusion**: F ≤ W(o) − νR(o) ≤ Σ_c w_c(o)[W^c − νR(c)] ≤ max_c[W^c − νR(c)].
- **Corners need not be admissible**: they are evaluation points for the upper
  bound, not feasible points. The bound F ≤ W(o) − νR(o) holds for all o in B;
  bounding the RHS by corner values is valid regardless of corner admissibility.

## Q7: PROVED — no critical silent hypotheses

- **z_i ≥ t**: not silent. U_i = 1−P_{i−1}Y_i ≥ 1−Y_1 = s (since P_{i−1} ≤ 1,
  Y_i ≤ 1−s). With t ≤ T(s−w)/m (outer constraint), z_i = T·A·U_i/m ≥ T·A·s/m
  = T(s−w)/m ≥ t. Derived in self-bound-dp §2.2.
- **w > 0**: the low-charge derivation uses λ_ℓ = p_ℓc_ℓ/w. At w=0 the term
  w·φ_i vanishes, so w=0 is a valid limiting case. Minor.
- **Y_N > 0**: stated explicitly ("η_N > 0").
- **a_i ∈ (0,1)**: needed for log(P) finite; standard.
- **U_i − w > 0**: follows from s > w (ω < 0.59 < 1).
- **Distinct costs**: not explicitly stated; likely inherited from block
  alignment. Not used in the cover argument itself.

## Numerical tests (own code)

All tests use my own Python implementation; no repo code imported.

| test | result |
|---|---|
| Interpolation Lemma on reward, 5 boxes × 10 cells × 200 pts | 0 violations, worst slack +9.0e−05 |
| DP with remainder padding, 5 boxes × 2000 pts | 0 violations of g ≤ 0 |
| Root box coverage, 10000 random admissible points | 0 outside |
| Direct F on 20000 random admissible paths | max F = 0.9534 < 1 |

Files: `numerical_test_v2.py` (Lemma + DP), `end_to_end_test.py` (direct F).

## Commands and exit codes

```
python3 numerical_test_v2.py    # exit 0
python3 end_to_end_test.py      # exit 0
```

## Conclusion

The mathematical chain self-bound (3) → order-dual §2 → order-dual-cover §1-2
is sound. All seven audit questions resolve to PROVED. The cover's conclusion
— that the RHS of (3) is below 1 on the admissible set, excluding j=2 at k=9
for all K < T — is mathematically valid, conditional on: (i) the inherited
inputs (block alignment, low-cost AM-GM bound, attainment with high equality),
and (ii) the correctness of the interval-arithmetic implementation in cover.cpp
(which I did not audit line-by-line). The README's proof sketches are correct
but extremely terse; a reader cannot verify the Lemma or the Jensen step without
filling in substantial details.
