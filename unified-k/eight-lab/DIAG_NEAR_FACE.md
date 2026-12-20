# DIAG_NEAR_FACE — Deletion of a small diagonal hazard near any a_i = 0 face

**Result.** Every hypothetical minimizing eight-cost diagonal below `K*`
has `a_i > 3/50000` for each of the seven hazards. Section 1 identifies the
tree on any zero-hazard face. Section 9 transports its seven-cost margin
using a derivative bound for the tree's total gain.

**Scope.** Equal-profit diagonal family only, at the eight-cost milestone
`tau* = 204903/250000`, `K* = 204903/45097`. Candidate domain `D` from
[DIAG_STATIONARY.md](DIAG_STATIONARY.md) and
[diag_stationary_finite_gate.py](diag_stationary_finite_gate.py): all
`a_i < 37/100`, `A = Σa_i ∈ [647/2048, 959/1024]`, `31/2000 < r < 2/5`
(so `x = 1/(1+r) ∈ (5/7, 2000/2031)`). The quantitative transport in §9
uses the stronger domain in DIAG_STATIONARY §10.

---

## 1. Which limit tree deletion preserves (arbitrary index)

**Claim.** For every index `i ∈ {1..7}` (0-based `0..6` in code), setting
`a_i = 0` in the eight-cost diagonal tree gives **exactly** the seven-cost
(6-hazard) diagonal tree on the reduced hazard vector
`(a_1,…,a_{i−1},a_{i+1},…,a_7)` at the **same** `x`, with identical `B` and
`L`. This holds for arbitrary rank — not only the first or last hazard.

**Proof sketch (structural).** Write node parameters `(j, z, w)` with
`β(j,z) := S_j + z` (`S_j = Σ_{u<j} a_u`). The edge via branch `b` from
`(j,z,w)` has `E = x(r + β_child)` (lemma L5) and child weight
`W = w·a_b(1−s)/(r + β_child)`. When `a_i = 0`:

* the branch-`i` edge has gain `g = 0`, so `W = 0` and its whole subtree
  contributes exactly `0` to `SM`, `SG`;
* every product `∏(1−a_u)` over a range containing `i` acquires the factor
  `1−0 = 1`; every sum `S_b` with `b > i` acquires `+0`;
* `q` loses the factor `(1−a_i) = 1` and `A` loses `+0`, so `M` is unchanged.

Mapping node `j ↦ j` for `j ≤ i` and `j ↦ j−1` for `j > i` (root `7 ↦ 6`)
identifies every surviving node of the 8-cost recursion with the
corresponding node of the 6-hazard recursion, with equal `s, g, zz, E, W`.
Induction from the root `(z,w) = (1,1)` gives equality of `SM`, `SG`, hence
of `B = 1 + M·SM` and `L = SG`. This is the analytic content of
[FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md) §4
("Deleting these zero coordinates yields exactly the shorter positive tree,
with the same limiting odds"), here verified index-by-index.

**Verification.** `python3 -B diag_near_face_verify.py delete` checks the
identity in exact `Fraction` arithmetic at random points of `D` for **each**
of the 7 indices, plus a sanity check that the generalized recursion matches
[diag_stationary_pilot.py](diag_stationary_pilot.py) `components` at `m=7`,
and that sampled reduced trees satisfy `B7/L7 > 231/50`.

**Consequence.** On every face `a_i = 0`, the point is a seven-cost diagonal
member, so the seven-cost theorem
([seven-cost/DIAGONAL-LOWER.md](../../seven-cost/DIAGONAL-LOWER.md),
checker `verify_diagonal_lower.py`, `diagonal(6, 4620, 1000)` proved
nonnegative on the **full closed cube** in `(a_1..a_6, s)`, `s = 1−x` — any
hazard order, any `x ∈ [0,1]`) gives `B/L ≥ 231/50 = 4.62 > K*` on the face.
Monotonicity `k_{m+1} < k_m` (FAMILY-INTERIOR Theorem 3) covers still
shorter trees.

## 2. Explicit uniform face margins

Two rigorous forms, both verified exactly
(`python3 -B diag_near_face_verify.py face`):

* **Welfare form.** `F = B/(B+L) ≥ (231/50)/(1+231/50) = 231/281` on every
  face, hence
  `F − τ* ≥ 231/281 − 204903/250000 = 172257/70250000 ≈ 2.452057e-3`,
  uniformly over all faces and all of `D`. No lower bound on `L` is needed.
* **Residual form.** With `Rs := 45097·B − 204903·L = 45097·(B − K*·L)`
  (positive iff `B/L > K*`), lemma L1 (`L ≥ q·x·A`, from the root edges:
  `SG ≥ q·Σ_root a_b·x = qxA`, all other edge terms nonnegative) gives on
  the face `a_i = 0`, for a point of `D` with `a_i ≤ eps`:

  ```
  Rs ≥ (231/50 − K*)·45097·L7 = (172257/50)·q7·x·A7
     ≥ (172257/50)·(63/100)^6·(5/7)·(647/2048 − eps)
     = 124039367465820966621/2560000000000000000 ≈ 48.4529   (eps = 1/1000)
  ```

  using `q7 ≥ (1−37/100)^6` (the other six hazards are `< 37/100` in `D`),
  `x > 5/7`, `A7 = A − a_i ≥ 647/2048 − eps`.

Sampled exact face residuals are far above the uniform bound (min `Rs ≈
3425..5159` over samples vs bound `48.45`), because the uniform bound uses
the pessimistic `q7 ≥ (63/100)^6`.

## 3. Factored tree lemmas (verified exactly, `diag_near_face_verify.py lemmas`)

Over `D` (and the near-face slab `a_i ∈ [0, eps]`), at every node/edge:

* **L1** `L = SG ≥ q·x·A` (root edges; all edge gains `g = a_b·x·(1−s) ≥ 0`,
  weights `≥ 0`, denominators `E ≥ 1−x > 0`).
* **L2** `B ≥ 1`. Indeed `δ := (1+r)(1/q−1) − A ≥ A²/2 > 0`
  (FAMILY-INTERIOR (1)) and `M = 1−q(1+xA) = q·x·δ > 0`, so
  `B = 1 + M·SM ≥ 1`.
* **L3** `SM = H` (total nonroot node weight): `B = 1 + M·SM` and
  `B = 1 + qxδH` (TRUE-RADIAL §2) with `M = qxδ`.
* **L4 (telescoping weight bound — the key factored estimate).** Every node
  weight satisfies `w_v ≤ 1 + A/r ≤ 1 + (959/1024)/(31/2000) < 61.45`.
  *Proof.* Along the path to `v` with branch indices `b_1 > … > b_k` and
  `u_e := a_{b_e}`, the edge factor is
  `a_{b_e}(1−s_e)/(r + β_{c_e}) ≤ u_e/(r + S_{b_e})`, and
  `S_{b_e} ≥ Σ_{e'>e} u_{e'}` (later branch indices are smaller, so their
  hazards lie in `S_{b_e}`). With suffix sums `σ_e = Σ_{e'>e}u_{e'}`:

  ```
  u_e/(r+σ_e) ≤ (r+σ_e+u_e)/(r+σ_e) = (r+σ_{e−1})/(r+σ_e),
  ∏_e u_e/(r+σ_e) ≤ (r+σ_0)/(r+σ_k) = (r + Σ_e u_e)/r ≤ (r+A)/r.
  ```

  This replaces the naive per-node bound `∏a_j/r^depth ≤ (A/(k·r))^k` of
  order `1e6..1e9` (depth ≤ 7, `A/r ≤ 60.5`) — the "huge naive Lipschitz
  constant" — by `61.45`. Verified exactly at every node of sampled points
  (max observed ratio `w_v/(1+A/r) = 0.349`).
* **L5** `E = x(r + β_child)` with `β = S_j + z` weakly decreasing along
  edges (`β_parent − β_child = a_b(1−s) + Σ_{u∈(b,j)}a_u + z ≥ 0`).

Measured maxima over 400 adversarial samples in `D` (floats, pilot):
`H = SM ≤ 15.7`, `G ≤ 1.02`, node weight `≤ 14.5`, `B ≤ 6.1`, `L ≤ 0.36`,
`min E ≈ 0.01535`.

## 4. Why the naive transport fails (measurements)

The transport step needs `sup |∂F/∂a_i|` (or `|∂Rs/∂a_i|`) on the near-face
slab `D ∩ {a_i ≤ eps}`. Measurements (`diag_near_face_pilot.py`):

* **Interval AD on slabs is useless.** First-order interval AD of `F` on
  boxes `B × [0,eps]` over the full coordinate ranges gives derivative
  enclosures `4.5e5` (2 subdivisions/axis, 112/128 boxes denominator-fail)
  and `1.0e7` (3 subdivisions, 663/2187 fail) — dependency explosion through
  the 128-node tree, exactly the failure mode DIAG_STATIONARY §7.1 reports.
  Direct value certification of `F > τ*` on boxes would need side
  `~2e-4` in all 7 free coordinates (`~1e19` boxes): infeasible.
* **Scale matters.** In `Rs` units the derivative reaches `|∂Rs/∂a_i| ≈
  1.3e6` (the `45097/204903` coefficients amplify `O(10)` tree
  derivatives), while the uniform face margin is only `48.45`. In **welfare
  units** the same samples give `max |∂F/∂a_i| = 2.23` against the uniform
  face margin `2.452e-3` — the welfare form is the right vehicle
  (`|∂F/∂t| ≤ max(|B'|,|L'|)/(B+L)` and `B+L ≥ B ≥ 1` by L2).
* **Empirical transport is mild.** Over 400 adversarial samples (half with
  `r` near `31/2000`), the worst per-point ratio
  `(F(z⁰) − τ*)/|∂F/∂a_i| = 0.029` (welfare) and `Rs(z⁰)/|∂Rs/∂a_i| =
  0.023` (`Rs` units); actual drops `Rs(z⁰) − Rs(z)` at `t = 1e-3` stay
  below `1347` against sampled face minima `≥ 2888`. An `eps` in the
  `1e-3..1e-2` range is expected to be certifiable.

## 5. Initial derivative approach

The pilot considered bounding `∂F/∂a_i` directly. The argument in §9 uses
the derivative of `B−K*L` instead. For the welfare derivative approach,
the required bound is on the whole segment to the projected face:

> If `|∂F/∂a_i| < M` along the segment to the face whenever
> `a_i ≤ eps_0`, then every hypothetical sub-`K*` minimizing diagonal has
> `a_i > min(eps_0, (172257/70250000)/M)` for each `i` (mean-value theorem in the
> single coordinate `a_i` along the segment from the face projection
> `z⁰`, using §2's welfare margin at `z⁰`).

## 6. Possible refinements of the pilot bounds

1. **Per-box analytic face margin.** On a box `B` of the 7 free
   coordinates, `margin(B) = (172257/50)·q7_lo(B)·x_lo(B)·A7_lo(B)` needs
   only interval bounds of a 6-factor product and sums — no tree
   dependency — and is far tighter than the uniform `48.45` when hazards
   are small.
2. **Mean-value derivative bound with telescoping clamps.** Evaluate
   `∂F/∂a_i` at the box midpoint exactly (dual numbers), and bound the
   column `|∂²F/∂a_i∂a_j|` over the box by forward propagation in which
   **every node weight interval is clamped to `[0, 1+A/r]` (L4)** and every
   `E` to `[x·r, x(r+A+1)]` (L5) — the clamps are what prevent the `1e15`
   explosion of the unclamped propagation. Per-box
   `eps_B = margin(B)/M(B)`; the family `{B × [0, eps_B]}` is the
   verifiable near-face box family; uniform `eps = min_B eps_B`.
3. **Rank-deletion transport (alternative).** The 8-cost seller
   distribution at `(a_{−i}, t, x)` matches the 7-cost distribution at scale
   `x' = (1−t)x` **exactly on ranks `> i`** (costs `c_j = 1−(1−t)P̃_{j−1}x`
   and masses `f̃_{j−1}` unchanged), while ranks `< i` keep costs and scale
   masses by `(1−t)`, and one mass `q̃t/P̃_{i−1}` is inserted at rank `i`.
   A tree coupling along this matching bounds the transport loss directly
   and treats arbitrary `i` uniformly.
4. **Stationarity refinement.** At the hypothetical minimizer,
   `E_r = 0` and `E₇ = 0` (DIAG_STATIONARY §§3–4) additionally constrain
   the point; combining them with the face margin can shrink the near-face
   region before any interval work.

## 7. Replay

```sh
cd unified-k/eight-lab
python3 -B diag_near_face_verify.py all      # exact proofs: delete, face, lemmas
python3 -B diag_near_face_pilot.py all        # float measurements: scales, treeq, deriv, slab
python3 -B diag_stationary_finite_gate.py     # candidate domain D (prerequisite)
python3 -B diag_stationary_flow_gate.py       # tighter candidate domain for §9
python3 -B diag_near_face_transport.py        # exact rational inequality in §9
```

`diag_near_face_verify.py` uses exact `Fraction` arithmetic throughout;
`diag_near_face_pilot.py` uses floats only for reported diagnostics
(measurements, not proofs). Both run single-core in seconds-to-minutes.

## 8. Files

| File | Role |
|---|---|
| [DIAG_NEAR_FACE.md](DIAG_NEAR_FACE.md) | This note |
| [diag_near_face_verify.py](diag_near_face_verify.py) | Exact verification: deletion identity (all indices), face margins, lemmas L1–L5 |
| [diag_near_face_pilot.py](diag_near_face_pilot.py) | Float pilot measurements: scales, tree quantities, derivatives, interval-slab limits |
| [diag_near_face_transport.py](diag_near_face_transport.py) | Exact constants for the uniform positive hazard floor |

## 9. Uniform transport bound using strict activation

Fix one hazard coordinate `k` of a hypothetical minimizing diagonal with
odds `K=B/L<K*`. Let its value be `t₁`. Vary only that hazard over
`t ∈ [0,t₁]` at fixed `r` and `x=1/(1+r)`. DIAG_STATIONARY §10 gives
`A(t) ≤ A_hi=403/512` and `r > r_lo=19/1000`. At the original point
`A(t₁) ≥ A_lo=177/512`.

For the normalized tree in §3, put `D_v=r+β_v` and `W_v=w_v D_v`. Then
`G=Σ_v W_v`, `H=Σ_v W_v/D_v`, `L=qxG` and `B=1+MH`. For a root
child at rank `i`, `W_v=a_i`. For an edge from a nonroot node at rank
`j` to rank `i<j`, write `P=∏_{i<u<j}(1−a_u)` and let `z` be the
parent's tree coordinate. The edge gain is `g=a_i[1−P(1−z)]) and the
child coordinate is `a_iP(1−z)`. The factor in `W_v` contributed by
this edge is `J=g/D_parent`. Since

    1−P(1−z) ≤ Σ_{i<u<j} a_u + z ≤ β_parent,

we have `0≤J≤a_i`. Each nonempty subset of the seven ranks determines
one decreasing path, with its weight bounded by the product of its
hazards. Thus `G≤T−1`, where `T=(1+A_hi/7)^7` bounds `∏(1+a_i)`
by AM–GM.

The parent coordinate `z` depends only on hazards with ranks at least
`j`. The three factors in `a_iP(1−z)` have disjoint sets of hazard
coordinates. Starting from the constant root coordinate, induction
gives `|z'|≤1` at every node, with the prime denoting differentiation
in `t`. The prefix sum in `D_v` uses the earlier ranks, so
`|D_v'|≤1` as well. Differentiate `J=g/D_parent` as follows.

* If `k=i`, put `f=1−P(1−z)≤β_parent`. Then
  `J'=f(1−a_i/D_parent)/D_parent` is between zero and one, since
  `D_parent≥a_i` and `f≤D_parent`.
* If `k<j` and `k≠i`, then `D_parent'=1` and
  `0≤g'≤a_i`. Thus `|J'|=|g'−J|/D_parent≤a_i/D_parent`.
* If `k≥j`, then `g'=a_iPz'` and `D_parent'=z'`, giving
  `|J'|=|(a_iP−J)z'|/D_parent≤a_i/D_parent`.

In particular,

    |J'| ≤ 1_{i=k} + a_i/r_lo.

The same last bound covers the derivative of the root factor `a_i`.
Differentiate each path product without dividing by any hazard. Summing
the terms with the factor `1_{i=k}` costs at most
`∏_{i≠k}(1+a_i)`. The root factor has derivative exactly
`1_{i=k}`, so only nonroot factors incur the additional cost
`a_i/r_lo`. A path with d ranks has d−1 such factors, at most
binom(d,2). Sum over pairs of ranks in the path to bound this cost by

    Σ_{i<j} a_i a_j ∏_{l≠i,j}(1+a_l)/r_lo ≤ T A_hi²/(2r_lo).

Thus `Σ_v |W_v′| ≤ V=T(1+A_hi²/(2r_lo))`.

All denominators are positive along the segment, including at `t=0`.
Also `M=1−q(1+xA)` has
`M'=[q/(1−t)]·[1−x+x(A+t)]≥0`, and `q'≤0`. Strict activation
at the original minimizing diagonal gives
`M(t₁)< K r q(t₁)x` by FAMILY-INTERIOR. Therefore throughout the segment
`0≤M(t)≤K* r q(t)x`. For `R=B−K*L`, the terms `M'H` and
`−K*q'xG` in its derivative are nonnegative. Group the remaining terms by node before
taking absolute values. The same derivative of W occurs in both sums.

    R′ ≥ Σ_v [(M/D_v − K* qx) W_v′ − M W_v D_v′/D_v²].

Since `0≤M/D_v≤K* qx`, the absolute coefficient of W_v′ is at most
`K* qx`. Also `|D_v′|≤1` and `Σ_v W_v≤T−1`, giving

    R′(t) ≥ −K* q(t)x [V+(T−1)/r_lo].

At `t=0`, deletion and the seven-cost floor give
`R(0)≥(231/50−K*)q(0)x(A(t₁)−t₁)`, using the root gain alone.
Integrating the derivative bound with `q(t)≤q(0)` gives

    R(t₁)/(q(0)x) ≥ (231/50−K*)(A_lo−t₁)
                    − t₁ K* [V+(T−1)/r_lo].

The right side is strictly positive at `t₁=3/50000` by the rational
check in [diag_near_face_transport.py](diag_near_face_transport.py) and
decreases in `t₁`. This contradicts `B/L<K*` throughout that closed
slab, uniformly in the deleted rank.
