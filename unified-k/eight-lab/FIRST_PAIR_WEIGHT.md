# FIRST_PAIR_WEIGHT — First-pair (m=0) aggregate H decrease under inverted swap

**Result.** Section 10 proves strict first-pair ordering at every
hypothetical minimizing diagonal below the milestone. Sections 1–9
record the preliminary decomposition and numerical investigation.

**Scope.** Same as [SWAP_ORDER.md](SWAP_ORDER.md): equal-profit diagonal
family, seven positive hazards, candidate domain `D'` = DIAG_STATIONARY
§10 domain (`A ∈ [177/512, 403/512]`, `19/1000 < r ≤ 15/64`,
`a_i < 3/10`) intersected with the DIAG_NEAR_FACE §9 floor
(`a_i > 3/125000`). First pair only (`m=0`, hazards `al[0]`, `al[1]`).
No git or delegation was used; single core; standard library only.

**Conventions.** As in SWAP_ORDER: hazards `al[0..6]` (0-based), root
rank 7, `r = (1-x)/x`, `q = prod(1-a_i)`, `A = sum a_i`,
`M = 1 - q(1+xA)`, `B = 1 + M*H`, `L = q*x*G`, `K = B/L`,
`p_j = sum_{u<j} a_u`. The first pair is `u = al[0]`, `v = al[1]`.

---

## 1. Background: what SWAP_ORDER §9 left open

[SWAP_ORDER.md](SWAP_ORDER.md) §9 proves SWAP-G for the first pair
(`u > v` ⇒ `dG > 0`) by grouping paths by their initial sequence of
ranks `≥ 2` and showing every per-prefix G contribution is nonnegative.
For H it identifies the obstruction:

> "For H, the prefix consisting of the root edge to rank 2 has `t=1`.
> Its direct rank-0 weight per unit w is `uv/[r+u(1−v)]`, which
> **increases** under the swap. The rank-1 edge has zero weight here.
> Thus a proof of SWAP-H needs cancellation between prefixes."

This note develops that cancellation: the **direct root decrease**
(Section 3) must dominate the **summed nonroot losses** (Section 4).

## 2. Exact prefix decomposition (proved)

Group every root-to-node path by its **maximal initial segment of ranks
`≥ 2`**. There are `2^5 = 32` such prefixes (subsets of `{2,3,4,5,6}`,
including the empty root prefix). After the prefix, only ranks 0 and 1
can follow (paths are strictly decreasing), giving exactly three
pair-related completions per prefix state `(j, z, w)`:

| Completion | H contribution (per unit `w`) | G contribution (per unit `w`) |
|---|---|---|
| direct edge → 0 | `T1 = u(1-(1-v)t)/(r+u(1-v)t)` | `u(1-(1-v)t)` |
| direct edge → 1 | `T2 = v(1-t)/(r+u+vt)` | `v(1-t)` |
| path → 1 → 0 | `T3 = T2·uvt/(r+u(1-vt))` | `T2·uvt` |

where `t = (1-z)·prod_{2≤i<j}(1-a_i)` is the gap product from the prefix
state to rank 1. The total per-prefix H contribution is
`h(u,v,t) = T1 + T2 + T3`.

**Swap invariance.** The prefix weight `w`, coordinate `z`, and parameter
`t` depend on the pair only through `u+v` (prefix sums `p_i` for `i≥2`
include both `u` and `v`; gap products involve only ranks `≥2`). They
are therefore **exactly invariant** under `(u,v) → (v,u)`. Verified
node-by-node in `decompose` mode.

**Decomposition theorem.** With `Δh(t) = h(v,u,t) - h(u,v,t)`:

```
dH = sum_{P} w_P · Δh(t_P)          (sum over all 32 prefixes)
dG = sum_{P} w_P · Δg(t_P)
```

Verified **exactly** (Fraction arithmetic) against `tree_eval` at every
tested configuration: `sum_P w_P·Δh(t_P) == dH` and
`sum_P w_P·Δg(t_P) == dG` with zero discrepancy. The root prefix
(empty path) has `w=1`, `t=0`; the remaining 31 prefixes are nonroot.

## 3. Direct root decrease (proved)

At the root prefix (`t=0`): `T3=0`, `T1 = u/r`, `T2 = v/(r+u)`. So

```
h(u,v,0) = u/r + v/(r+u)
h(v,u,0) = v/r + u/(r+v)

Δh(0) = h(v,u,0) - h(u,v,0)
      = (v-u)/r + u/(r+v) - v/(r+u)
      = -(u-v)/r + (u-v)(r+u+v)/[(r+u)(r+v)]
      = -(u-v)·u·v / [r·(r+u)·(r+v)]          (ROOT-DEC)
```

The first term `-(u-v)/r` is the decrease from the direct `root→0` edge
(`u/r → v/r`). The second term `+(u-v)(r+u+v)/[(r+u)(r+v)]` is the
increase from the direct `root→1` edge (`v/(r+u) → u/(r+v)`). Their sum
is strictly negative when `u > v` (since `u·v > 0`). Verified at 200
exact `(u,v,r)` triples in `root` mode.

**Root decrease magnitude:** `root_dec := |Δh(0)| = (u-v)uv/[r(r+u)(r+v)]`.

## 4. Nonroot losses and the bound strategy

For nonroot prefixes (`t > 0`), `Δh(t)` can be **positive** (a loss).
The function `Δh(t)` starts at `Δh(0) < 0`, crosses zero at some
`t* ∈ (0,1)`, reaches a positive maximum at intermediate `t`, and
returns to `Δh(1) = uv/(r+v(1-u)) - uv/(r+u(1-v)) > 0`.

The proof strategy is:

1. **Bound each nonroot loss:** `Δh(t) ≤ Λ(u,v,r) · t · root_dec` for
   some explicit `Λ`.
2. **Sum over prefixes:**
   `sum_{P nonroot} w_P·Δh(t_P) ≤ Λ · root_dec · sum_{P nonroot} w_P·t_P`.
3. **Bound the summed incoming weights:**
   `sum_{P nonroot} w_P·t_P ≤ S(u,v,r, a_2..a_6)` using `D'` restrictions.
4. **Close:** `Λ · S < 1` on `D'`, giving
   `sum nonroot loss < root_dec`, hence `dH = -root_dec + nonroot < 0`.

### 4.1 Empirical bound product

At every tested `D'` configuration, the product

```
product = max_{t∈(0,1]} [Δh(t)/(t·root_dec)]  ·  sum_{P nonroot} w_P·t_P
```

is **strictly less than 1** (worst observed: 0.80 over 600 configs).
The two factors are anti-correlated:

| Regime | `max Δh(t)/(t·root_dec)` | `sum w_P·t_P` | product |
|---|---|---|---|
| small `r`, large high-rank hazards | ~0.18 | ~4.3 | ~0.77 |
| large `r`, near-diagonal `u≈v` | ~0.44 | ~0.33 | ~0.15 |
| large `r`, extreme ratio `u>>v` | ~0.21 | ~3.0 | ~0.62 |

When `sum_wt` is large (small `r` inflates prefix weights), the root
decrease `root_dec ∝ 1/r` is also large, keeping `Δh(t)/root_dec`
small. When `Δh(t)/root_dec` is large (near-diagonal, where
`root_dec ∝ (u-v)` is small), the prefix weights are moderate.

### 4.2 Actual nonroot/root ratio

The actual ratio `sum_{P nonroot} w_P·Δh(t_P) / root_dec` is at most
**0.382** over all 664 tested configurations — far below 1. The worst
case sits at large `r` (`r = 15/64`) with extreme ratio `u/v ≈ 5`.

## 5. Exact search results

`search` mode (`python3 -B first_pair_weight.py search --nsamp 500 --seed 777`):

* **664 inverted-first-pair configurations** tested in exact Fraction
  arithmetic: 500 random `D'` points (forced `a_0 > a_1`) plus
  adversarial corners (domain extremes in `r`, extreme ratios
  `u/v ∈ [5, 10^4]`, near-diagonal offsets `ε ∈ [10^-6, 10^-1]`, floor
  pairs, large high-rank hazards).
* **Zero violations** of `dH < 0`.
* Worst (largest) `dH = -7.4e-14` (floor pair at `r = R_HI`).
* Worst ratio nonroot/root = **0.382**.
* Every config re-verifies the decomposition (Section 2) and the root
  formula (Section 3) exactly.

Saved output: [first_pair_weight_results.json](first_pair_weight_results.json).

This extends the SWAP_ORDER §4 search (which tested all six pairs but
with fewer first-pair-specific adversarial configs) with targeted
first-pair adversarial sampling.

## 6. What remains for a complete proof

The gap is step 4 of Section 4: an **analytic bound** `Λ(u,v,r)` on
`max_t Δh(t)/(t·root_dec)` and an **analytic bound** `S` on
`sum_P w_P·t_P` such that `Λ·S < 1` is provable on `D'`.

Specific sub-problems:

1. **Bound `Λ`.** The maximum of `Δh(t)/(t·root_dec)` over `t ∈ (0,1]`
   appears to be attained at intermediate `t` and is largest near the
   diagonal `u≈v` with large `r`. A closed form for
   `lim_{u→v} Δh(t)/(t·root_dec)` (which is finite and independent of
   `u-v`) would anchor the bound.
2. **Bound `S`.** `sum_P w_P·t_P` is dominated by depth-1 prefixes:
   `sum_{i=2}^{6} a_i·prod_{2≤j<i}(1-a_j)/(r+p_i)`. This is a left
   Riemann sum for `∫ dp/(r+p)`, bounded by `log(1+A/r)`, but the
   deeper prefixes add a nontrivial remainder.
3. **Combine.** The anti-correlation in Section 4.1 suggests
   `Λ·S < 1` might follow from `D'` restrictions (`r ≥ 19/1000`,
   `A ≤ 403/512`, `a_i < 3/10`) without needing the full strength of
   either bound individually. Strict activation
   (`M·G < B·r`, DIAG_STATIONARY §2) has not been needed so far but
   may tighten the near-diagonal regime.

## 7. Relation to SWAP and the dK identity

With `dG > 0` proved for the first pair (SWAP_ORDER §9) and `dH < 0`
conjectured here, the exact identity

```
dK = (M·G·dH - B·dG) / (q·x·G·G')
```

would give `dK < 0` (both terms negative), proving SWAP for `m=0`.
Since `F = K/(1+K)` is increasing in `K`, this also gives `dF < 0`.
Combined with the bubble-sort induction of SWAP_ORDER §5 (which needs
SWAP at all six pairs, not just `m=0`), the first-pair result is one
of six needed lemmas.

## 8. Replay

From this directory, single core, standard library only, assertions
enabled:

```sh
python3 -B -u first_pair_weight.py decompose    # exact decomposition proof (~1 s)
python3 -B -u first_pair_weight.py root         # root decrease formula (~1 s)
python3 -B -u first_pair_weight.py search --nsamp 500 --seed 777 \
    --out first_pair_weight_results.json         # counterexample search (~13 s)
python3 -B -u first_pair_weight.py bound --nsamp 500 --seed 31415
python3 -B -u first_pair_weight.py all --nsamp 200
```

All proof paths use exact `Fraction` arithmetic. Floats appear only in
reported diagnostics and random sampling (rationalized with
`limit_denominator`). Saved output:
[first_pair_weight_results.json](first_pair_weight_results.json).

## 9. Limitations

* **No analytic proof of SWAP-H at m=0 yet.** The evidence is exact and
  extensive (664 configs, zero violations, worst ratio 0.382) but a
  finite search is not a proof. The bound strategy of Section 4 is
  validated empirically (product < 0.80 over 600 configs) but the
  analytic bounds `Λ` and `S` are not yet derived.
* **First pair only.** The decomposition and root formula are specific
  to `m=0`. Other pairs (`m=1..5`) have different prefix structure
  (ranks below the pair also exist) and are not addressed here.
* **Domain.** Same `D'` as SWAP_ORDER: equal-profit diagonal, seven
  hazards, DIAG_STATIONARY §10 ∩ DIAG_NEAR_FACE §9 floor. Off-diagonal
  sellers, unrestricted `γ_8`, adverse ties, and degenerate faces are
  out of scope.
* **Vanishing margins.** As in SWAP_ORDER §4, the margin `dH` vanishes
  at floor pairs and near the diagonal, blocking naive uniform-margin
  mesh proofs. The ratio nonroot/root does **not** appear to approach
  1 anywhere in `D'` (worst 0.382), which is encouraging for the bound
  strategy but not yet proved.

## 10. Files

| File | Role |
|---|---|
| [FIRST_PAIR_WEIGHT.md](FIRST_PAIR_WEIGHT.md) | This note |
| [first_pair_weight.py](first_pair_weight.py) | Exact decomposition, root formula, search, bound product |
| [first_pair_weight_results.json](first_pair_weight_results.json) | Saved exact search output |

## 10. Aggregate proof via the outgoing flow

Suppose 0<v<u≤3/10, r>0 and A<1. Write R=uv(u−v)/[r(r+u)(r+v)]
for the root decrease. The following bound holds throughout 0≤t≤1.

    Δh(t) ≤ R (r+u+v+1−t)/[(1−u)(1−v)].                 (10)

To verify it let n/d=h(u,v,t) and m/e=h(v,u,t) as in
[first_pair_flow.py](first_pair_flow.py). Indeed the second and third
terms of §2 combine to v(1−t)(r+u)/[(r+u+vt)(r+u(1−vt))].
All denominators are positive. The script divides md−ne exactly by
uv(u−v), obtaining C. The polynomial to check is

    (r+u+v+1−t)de − C r(r+u)(r+v)(1−u)(1−v).

For each variable y=u,v,t of degree D substitute y=bz/(1+z)
with b=3/10,3/10,1 respectively and multiply by (1+z)^D.
For b=3/10 also multiply by 10^D. Thus a power i contributes to
power j≥i with multiplier binom(D−i,j−i) times 3^i 10^(D−i)
for the first two variables. All resulting coefficients including
the r powers are nonnegative. Continuity includes the upper endpoints.
Replay with SymPy using `uv run --with sympy python -B first_pair_flow.py`.

Now consider the prefix tree of §2. For each nonempty prefix P
ending at (j,z), put D=r+p_j+z. The outgoing normalized gains
to ranks i from 2 through j−1 sum to

    Σ a_i [1−(1−z)∏_{i<l<j}(1−a_l)]
      = p_j−u−v−(1−z)(1−∏_{2≤l<j}(1−a_l)).

Subtracting this from D gives exactly r+u+v+1−t. Multiply by w_P
and sum. Every outgoing edge cancels its child's w D. The remaining
root edges have total gain A−u−v. Thus

    Σ_{P nonempty} w_P (r+u+v+1−t_P) = A−u−v,
    ΔH ≤ −R + R (A−u−v)/[(1−u)(1−v)]
       = −R (1−A+uv)/[(1−u)(1−v)] < 0.

By SWAP_ORDER §9, ΔG>0, so the swap strictly decreases B/L.
At u=v>0 divide by u−v before taking the limit from above.
The left side tends to ∂₁H−∂₀H and the right side stays strictly
negative. Similarly ∂₁G−∂₀G≥0. The derivatives of q and M cancel
in this direction at equality, so ∂₁K−∂₀K<0. An interior minimum
cannot have equality. DIAG_STATIONARY §10 supplies A≤403/512 and
the individual caps at a hypothetical sub-milestone minimizer.
Consequently a₀<a₁ there. Later pairs require additional work.
