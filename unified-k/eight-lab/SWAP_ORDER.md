# SWAP_ORDER — Finite adjacent-swap attack on ADJACENT_GATE C1

**Status.** The finite swap `sigma_m` (exchange `a_m <-> a_{m+1}`) keeps
`q = prod(1-a_i)` and `A = sum a_i` — hence `M = 1 - q(1+xA)` and `x` —
**exactly** fixed, and with the other five hazards frozen it is the unique
nontrivial move of the pair on the level set `{q, A fixed}`. The exact
difference identity

```
dK = K' - K = (M*G*dH - B*dG) / (q*x*G*G'),      dG = G'-G, dH = H'-H
```

reduces the claim **SWAP** ("`B/L` strictly decreases when an inverted
neighboring pair `a_m > a_{m+1}` is swapped into order", equivalently `F`
decreases since `F = K/(1+K)`) to the sign lemma **SWAP-GH**
(`a_m > a_{m+1}` ⇒ `dG > 0` and `dH < 0`), given `M, B, q, x, G, G' > 0` on
`D'` — and `M > 0` is proved exactly by an AM-GM bound (section 2). The
finite-swap structure theorem is proved exactly (section 3): only `p_{m+1}`
moves among prefix sums, and exactly the 31 nodes with
`S ∩ {m,m+1} = {}` are fixed — jump nodes included, which is stronger than
the infinitesimal case of ADJACENT_GATE §3.2. SWAP, SWAP-G and SWAP-H
survived all 4522 exact adversarial configurations tested with zero
violations (section 4); the worst margins sit at floor pairs and near
the diagonal, where they vanish.

A node-wise recursive proof of SWAP-GH is **obstructed** (per-node signs
are mixed, section 5); the aggregate signs held everywhere tested.
Conditional on SWAP, no `F`-minimizer over `D'` has an inverted adjacent
pair, and bubble-sort induction on the inversion count makes the weakly
increasing ordering the unique minimizer over each permutation orbit
(verified exactly on full 7! orbits, section 5). No `EQUAL_ADJACENT`
conjecture exists anywhere in the repo; the equal-adjacent (diagonal) case
is challenged with near-diagonal margins and finite triple moves keeping
`q, A` fixed (section 6).

**Scope.** Same as [ADJACENT_GATE.md](ADJACENT_GATE.md): equal-profit
diagonal family only, seven positive hazards, candidate domain `D'` =
the section-10 domain of [DIAG_STATIONARY.md](DIAG_STATIONARY.md)
(`A in [177/512, 403/512]`, `19/1000 < r <= 15/64`, `a_i < 3/10`)
intersected with the near-face floor `a_i > 3/125000` of
[DIAG_NEAR_FACE.md](DIAG_NEAR_FACE.md) section 9. The swap stays inside
`D'` (every domain constraint is permutation-invariant). Nothing here
addresses off-diagonal sellers, unrestricted `gamma_8`, adverse ties, or
degenerate faces. No git or delegation was used; single core; standard
library only.

**Conventions.** As in ADJACENT_GATE: hazards `al[0..6]` (0-based); the
docs' 1-based `a_i` is `al[i-1]`; root rank 7; `r = (1-x)/x`,
`q = prod(1-a_i)`, `A = sum a_i`, `M = 1 - q(1+xA)`, `p_j = sum_{u<j} a_u`;
`G = sum_v Wcal_v`, `H = sum_v W_v` (normalized tree sums of
[adjacent_gate.py](adjacent_gate.py)), `B = 1 + M*H`, `L = q*x*G`,
`K = B/L` (own odds), `F = B/(B+L) = K/(1+K)`; `tau* = 204903/250000`,
`K* = 204903/45097`.

---

## 1. The finite swap keeps `q, A` fixed — and is the only such move

`sigma_m` exchanges `a_m <-> a_{m+1}`. `q` and `A` are symmetric in the
pair, so `q`, `A`, `M`, `x` are exactly invariant, and every `D'`
constraint (the `A` range, the per-hazard floor/cap, the `r` range) is
permutation-invariant, so `sigma_m C in D'` whenever `C in D'`.

**Uniqueness.** With the other five hazards frozen, a pair `(u', v')`
with `u' + v' = u + v` and `(1-u')(1-v') = (1-u)(1-v)` also satisfies
`u'v' = uv` (expand the product and cancel the equal sums), so
`{u', v'} = {u, v}` as sets: the level set `{q, A fixed}` in the
`(a_m, a_{m+1})` plane is exactly the two orderings of the pair. The swap
is therefore the **unique nontrivial finite move** of the pair keeping
`q, A` fixed — the exact finite analogue of the infinitesimal direction
`delta_m = ∂_m - ∂_{m+1}` of ADJACENT_GATE §2, but with `q` exactly
preserved. (`delta_m` changes `q` at first order unless `a_m = a_{m+1}`;
that is why the infinitesimal gate residual carries the explicit term
`-(1+H)(a_m-a_{m+1})/((1-a_m)(1-a_{m+1}))`, while the finite identity of
section 2 has no such term — the whole finite effect is tree-carried.)

## 2. Exact reduction: the finite difference identity and `M > 0`

`K = B/L = (1+MH)/(q*x*G)`. Under `sigma_m`, `q`, `x`, `M` are fixed, so
with `dG = G'-G`, `dH = H'-H`:

```
dK = [(1+MH')G - (1+MH)G'] / (q*x*G*G')
   = (M*G*dH - B*dG) / (q*x*G*G').                                    (ID)
```

Verified in exact `Fraction` arithmetic at every tested configuration
(`structure` and `search` modes assert it). Since `F = K/(1+K)` is
strictly increasing in `K`, `sign(dF) = sign(dK)`: "`B/L` decreases"
⟺ "`F` decreases".

**Lemma 0 (proved exactly).** On `D'`: `q > 0`, `x > 0`, `M > 0`,
`B >= 1`, `G, G' > 0`, `H, H' >= 0`, `L, L' > 0`.

* `M > 0` by AM-GM: the seven factors `(1-a_i)` are positive with fixed
  sum `7-A`, so `q <= (1-A/7)^7`. With `x <= X_MAX := 1/(1+R_LO)` and
  `A > 0`, `q(1+xA) <= g(A) := (1-A/7)^7 * (1 + X_MAX*A)`. Now
  `g'(A) = (1-A/7)^6 * [(X_MAX-1) - (8/7)*X_MAX*A] < 0` because
  `X_MAX < 1` and `A > 0`, so `g` is strictly decreasing on
  `[A_LO, A_HI]` and `q(1+xA) <= g(A_LO)` =
  `(3407/3584)^7 * (1 + (1000/1019)*(177/512)) < 1` exactly
  (≈ 0.939491661966; asserted as an exact `Fraction` inequality in
  `structure` mode). Hence `M = 1 - q(1+xA) >= 1 - g(A_LO) > 0`.
* Nonnegativity by induction on the recursion `tree(j, z, w)` of
  [adjacent_gate.py](adjacent_gate.py): the root has `z = 1`, giving
  `s = 0`, `zz = 0`; if `0 <= z < 1` then
  `s = Gap(i,j)*(1-z) in [0, 1-z]` and `zz = a_i*s in [0, a_i(1-z))`, so
  `0 <= z < 1` propagates; `g = a_i*x*(1-s) >= 0`;
  `E = x*(r + p_i + zz) > 0` since `r > 0`, `p_i >= 0`, `zz >= 0`;
  `W = w*g/E >= 0`. Root edges have `g = a_i*x > 0`, so `H, G, L > 0`
  strictly and `B = 1 + M*H >= 1`. All signs are also asserted exactly at
  every evaluated point in `search` mode.

**Reduction.** If **SWAP-GH** holds — `a_m > a_{m+1}` ⇒ `dG > 0` and
`dH < 0` — then `M*G*dH < 0` and `-B*dG < 0`, so (ID) gives `dK < 0`:
**SWAP follows from SWAP-GH** (plus Lemma 0). Antisymmetry:
`dK(v,u) = -dK(u,v)`, and likewise `dG`, `dH`, because swapping the pair
values exchanges the two configurations; so testing inverted pairs
suffices, and on the diagonal `u = v` the swap is the identity with
`dK = dG = dH = 0` exactly.

## 3. Finite-swap structure theorem (proved by path induction; verified exactly)

Under `sigma_m`:

1. **Prefix sums.** Only `p_{m+1}` moves, by exactly `a_{m+1} - a_m`:
   `p_j` for `j <= m` excludes both pair members, `p_j` for `j >= m+2`
   includes both.
2. **Gap products.** `Gap(i,j) = prod_{u=i+1}^{j-1} (1-a_u)` is exactly
   invariant whenever the range contains both `m` and `m+1` (it contains
   the symmetric factor `(1-a_m)(1-a_{m+1})`) or neither; ranges
   containing exactly one member occur only on edges `(m+1 -> i)` with
   `i <= m-1` (contains `m`) and `(j -> m)` with `j >= m+2` (contains
   `m+1`).
3. **Node classification.** A node `v` with subset `S` (reached by the
   decreasing path of `S`) is **exactly invariant** (`Wcal`, `D`, `w`, `g`
   all unchanged) iff `S ∩ {m, m+1} = {}`. That is 31 of the 127 nonroot
   nodes fixed; only the 96 local nodes can move. *Proof:* induction
   along the decreasing path. An edge `(j -> i)` changes only if `a_i`
   changes (`i in {m, m+1}`), `p_i` changes (`i = m+1`), its gap range
   contains exactly one member (both endpoints in `{m, m+1}` by item 2),
   or `(z_j, w_j)` changed; each case forces an endpoint of the edge into
   `S ∩ {m, m+1}`, and if no edge on the path changes then `(z, w)`
   propagate unchanged. Unlike the infinitesimal `delta_m`
   (ADJACENT_GATE §3.2), **jump nodes** (path skips both pair members but
   crosses from above to below) are exactly fixed under the finite swap:
   their jump-edge gap contains both members.

Verified exactly at 6 points × 6 pairs (`structure` mode): the counts
31/96, the invariance of `q, A, M`, item 1, item 3 node-by-node, the
identity (ID), `F = K/(1+K)`, and a cross-check of `B, L` against
`diag_stationary_pilot.components` at base and swapped points.

## 4. Claims tested and exact search results

Tested on `D'` in exact `Fraction` arithmetic (no floats anywhere in
`search`/`sort`/`diagonal`; floats appear only inside the random draws of
`sample_point`, rationalized with `limit_denominator(10^6)`):

| Claim | Statement (for pair `m` at config `C`) | Result |
|---|---|---|
| SWAP | `a_m > a_{m+1}` ⇒ `K(sigma_m C) < K(C)` (B/L decreases) | **held**: 4522/4522 exact configs (2045 inverted), 0 violations |
| SWAP-G | `a_m > a_{m+1}` ⇒ `G(sigma_m C) > G(C)` | **held**: 4522/4522 |
| SWAP-H | `a_m > a_{m+1}` ⇒ `H(sigma_m C) < H(C)` | **held**: 4522/4522 |
| EQ | `a_m = a_{m+1}` ⇒ `dK = dG = dH = 0` (identity swap) | **held**: 210/210 equal-pair configs, exactly 0 |

Adversarial exact samples: random points of `D'`; domain corners in `A`
and `r`; floor rows (`a_i → 3/125000`); cap rows (`a_i → 3/10`); per pair
`m`: inverted ratios `a_m/a_{m+1} in {1+10^-6, 6/5, 2, 8}`, ordered ratios
`{1-10^-6, 4/5, 1/2, 1/8}`, near-diagonal offsets `±10^-2, ±10^-6`, floor
pairs (inverted/ordered/equal), cap pairs; all six pairs; natural
orderings at every base point.

Saved run (`search --nsamp 60 --den 10000 --seed 7`,
[swap_order_results.json](swap_order_results.json)): 66 base points
(60 random + adversarial corners), **4522 configurations**
(2045 inverted, 2267 ordered, 210 equal pairs), 9044 exact tree
evaluations in 93 s, every one re-checking the identity (ID), the
`q, A, M` invariance, and the Lemma-0 signs. **Zero violations** of
SWAP, SWAP-G, SWAP-H. Worst (smallest) margins over inverted pairs:
`max dK = -3.4e-17`, `min dG = +2.3e-18`, `max dH = -1.9e-17`, all at
near-diagonal pairs (`a_m/a_{m+1} = 1 + 10^-6`); a `den = 10^6` pilot
(447 configs) additionally put the worst margin at floor pairs
(`-1.0e-14`). A separate exact run at `den = 10^6`, `nsamp = 6` also
passed 447/447.

Worst margins sit at floor pairs and near the diagonal and vanish there
(same caveat as C1 in ADJACENT_GATE §4: no uniform-margin mesh proof is
possible without an analytic argument).

## 5. Recursive proof status, conditional theorem, and exact obstruction

**Conditional theorem (proved modulo SWAP).** If SWAP holds at every
`D'` configuration with an inverted adjacent pair, then no global
minimizer of `F` over `D'` has an inverted adjacent pair — swapping it
gives a feasible `D'` point (section 1) with strictly smaller `F`.
Moreover, bubble-sort induction on the inversion count: repeatedly
swapping the leftmost inverted adjacent pair strictly decreases `K` at
every step, all intermediate configurations are permutations of the
original multiset hence remain in `D'`, and the process terminates at the
weakly increasing ordering, which is therefore the strict minimizer of
`K` over the entire permutation orbit. Verified exactly
(`sort --npoints 6 --orbit 1 --den 10000 --seed 11`,
[swap_order_sort.json](swap_order_sort.json)): 6 random points
bubble-sorted with 79 swaps total (7–20 per point), **strict decrease of
`K` at every single swap** and weakly increasing order reached each time;
and one full permutation orbit of 7! = 5040 distinct orderings evaluated
exactly: the **unique argmin is the sorted ordering** (`K_min = K_sorted`,
`n_argmin = 1`), and all 1500 adjacent-swap sign checks on 250 sampled
orbit elements (250 × 6 pairs) have the expected sign.

**Recursive proof attempt for SWAP-GH.** Set up the call-state
functionals of the recursion `tree(j, z, w)`: for a call state
`sigma = (j, z, w)` let `h(sigma) = sum W` and `c(sigma) = sum W*D` over
all nodes created in the call and its descendants, so
`h(j,z,w) = sum_{i<j} [W_i + h(i, zz_i, W_i)]` and similarly for `c`,
with `H = h(7,1,1)`, `G = c(7,1,1)`. By section 3.3, call states whose
path avoids `{m, m+1}` are exactly fixed, so the changed region is
exactly the calls whose path meets `{m, m+1}`; a recursive proof would
compare `h, c` call-by-call over this region, propagating `(dz, dw)`.

**Exact obstruction to a node-wise proof.** The per-node sign tally over
the 96 moved nodes at inverted-pair swaps (exact, `structure` mode) shows
signs are **not** uniform per node:

| node class `(m in S, m+1 in S)` | nodes | `dW < 0` | `dW > 0` | `dW = 0` | `dWcal < 0` | `dWcal > 0` | `dWcal = 0` |
|---|---|---|---|---|---|---|---|
| (False, True) | 288 | 0 | 176 | 112 | 0 | 176 | 112 |
| (True, False) | 288 | 159 | 11 | 118 | 163 | 0 | 125 |
| (True, True) | 288 | 0 | 61 | 227 | 0 | 61 | 227 |

(Exact tally over the moved nodes at inverted-pair swaps in `structure`
mode, 6 points × 6 pairs; `dW` is the node's contribution to `dH`,
`dWcal` to `dG`.) In particular nodes with `m in S`, `m+1 not in S`
contribute `dW` of both signs (159 negative vs 11 positive), so no
per-node sign lemma holds; any recursive proof must aggregate weighted
contributions across the changed call region. The precise remaining
lemma is the aggregate inequality `M*G*dH - B*dG < 0` (equivalently
SWAP-GH) over that region.

**Exact obstruction to the finite route.** An exact `D'` configuration
with an inverted pair and `dK >= 0` would refute SWAP outright (it would
not touch the infinitesimal C1, a different claim). None was found in
4522 exact adversarial configurations (plus 447 in a `den = 10^6`
pilot). Two structural obstructions to proof strategies are exact:
(i) the swap margin vanishes as the pair approaches the floor or the
diagonal (worst tested margins `dK = -3.4e-17` near-diagonal and
`-1.0e-14` at floor pairs), blocking uniform-margin mesh proofs;
(ii) the per-node sign mixing above blocks node-wise induction.

## 6. EQUAL_ADJACENT challenge

**Presence check.** `grep -rn "EQUAL_ADJACENT"` over every `.md` and
`.py` file of the repository returns nothing: no `EQUAL_ADJACENT`
conjecture exists. The equal-adjacent situation is present only as the
diagonal case `a_m = a_{m+1}` of C1/C1a' in ADJACENT_GATE §4. It is
challenged here with finite moves keeping `q, A` fixed (`diagonal` mode,
all exact):

* **(a) Diagonal blindness of pair swaps.** On the exact diagonal the
  swap is the identity: `dK = 0` exactly at all 180 tested diagonal
  configurations. Pair swaps alone cannot exclude equality — an exact
  obstruction to the swap route on the diagonal.
* **(b) Near-diagonal margins.** For inverted pairs `a_m = v + eps`,
  `a_{m+1} = v` with `eps = 10^-k`, `k in {2,3,4,6,8}`: `dK < 0` at all
  1800 tested configurations (both sides: ordered `v - eps` gives
  `dK > 0` throughout), with `dK/eps` converging to a negative constant
  as `eps -> 0` — e.g. over the 180 configs per `eps`, `dK/eps` lies in
  `[-10.60, -0.0019]` at `eps = 10^-8` and `[-10.94, -0.0033]` at
  `eps = 10^-2` — linear scaling, the finite echo of the infinitesimal
  gate residual on the diagonal (C1a' territory).
* **(c) Finite triple moves.** From a diagonal configuration
  (`a_m = a_{m+1} = v`), move a third hazard `w` (at position `t3 =
  m+2` or `m-1`) into a pair slot: the image keeps the multiset, hence
  `q, A`, fixed and is nontrivial on the diagonal. Over 600 exact image
  cases from 180 diagonal configurations: **326 images strictly decrease
  `K`, 274 strictly increase, 0 are zero**; per configuration, 132 of
  180 admit at least one decreasing image (equality is not locally
  minimal there — a feasible `q, A`-preserving move with lower `F`
  exists), while 48 have all tested images increasing. So triple moves
  challenge equality at many but not all diagonal configurations; they
  do not uniformly exclude it.

## 7. Proved vs conjectured

* **Proved exactly** (replay `structure`, `Fraction` arithmetic): Lemma 0
  including the `M > 0` AM-GM bound; the identity (ID); the structure
  theorem of section 3 (prefix sums, gap products, the 31/96 node
  classification with jump nodes fixed); uniqueness of the swap on the
  `{q, A}` level set; antisymmetry `dK(v,u) = -dK(u,v)`; the reduction
  SWAP-GH ⇒ SWAP; the conditional minimizer and bubble-sort orbit theorem
  of section 5 (modulo SWAP).
* **Conjectured, with exact counterexample searches only**: SWAP, SWAP-G,
  SWAP-H on `D'`; the near-diagonal linear scaling; the triple-move sign
  pattern of section 6(c).
* **Out of scope**: off-diagonal sellers, unrestricted `gamma_8`,
  adverse ties, degenerate faces (as in ADJACENT_GATE).

## 8. Replay (exact)

From this directory, single core, standard library only, assertions
enabled:

```sh
python3 -B -u swap_order.py structure                  # structure theorem + (ID) + M>0 (~1 s)
python3 -B -u swap_order.py search --nsamp 60 --den 10000 --seed 7 --out swap_order_results.json    # saved run (93 s)
python3 -B -u swap_order.py sort --npoints 6 --orbit 1 --den 10000 --seed 11 --out swap_order_sort.json
python3 -B -u swap_order.py diagonal --nsamp 30 --den 10000 --seed 23 --out swap_order_diagonal.json
python3 -B -u swap_order.py all --nsamp 40             # everything at pilot scale
```

`--den` bounds the sampling denominators (`limit_denominator`); the
saved runs use `10^4` for speed, and a `den = 10^6` pilot
(`search --nsamp 6`, 447 configs) gave the same signs. `structure`,
`search`, `sort`, `diagonal` use exact `Fraction` arithmetic end to end
and assert every identity they rely on; run with `-B` and assertions
enabled. Saved outputs:
[swap_order_results.json](swap_order_results.json),
[swap_order_sort.json](swap_order_sort.json),
[swap_order_diagonal.json](swap_order_diagonal.json),
[swap_order_run.log](swap_order_run.log).

## 9. Files

| File | Role |
|---|---|
| [SWAP_ORDER.md](SWAP_ORDER.md) | This note |
| [swap_order.py](swap_order.py) | Exact finite-swap machinery: structure theorem, SWAP/SWAP-G/SWAP-H search, bubble-sort + orbit check, diagonal challenge |
| [swap_order_results.json](swap_order_results.json) | Saved exact search output (all configurations, worst margins, violations) |
| [swap_order_sort.json](swap_order_sort.json) | Saved bubble-sort and permutation-orbit output |
| [swap_order_diagonal.json](swap_order_diagonal.json) | Saved diagonal / near-diagonal / triple-move output |
| [swap_order_run.log](swap_order_run.log) | Saved run log |

## 9. Strict gain improvement for the first pair

For any open seven-hazard vector with u=a₀>v=a₁, swapping the first
two hazards strictly increases G at every r>0. This proves SWAP-G
for m=0 without stationarity or scalar restrictions.

Use the normalized recursion in DIAG_NEAR_FACE §9. Group paths by
their initial sequence of ranks ≥2. For each such prefix ending at
(j,z), including the empty prefix (7,1), its weight w is unchanged
since all its denominators involve the pair only through u+v.
Set t=(1−z)∏_{2≤i<j}(1−a_i). The direct gains per unit w from ranks
0 and 1 sum to

    u[1−(1−v)t] + v(1−t) = (u+v)(1−t)+uvt.

This is symmetric. The only additional path is 1 followed by 0.
Its first edge produces weight v(1−t)/(r+u+vt), and its next gain
is uvt. Thus the change in G per unit w is

    uvt(1−t) [u/(r+v+ut) − v/(r+u+vt)]
    = uv t(1−t)(u−v)(r+u+v)/[(r+v+ut)(r+u+vt)].

Every contribution is nonnegative. The single root edge to rank 3
has positive weight and t=1−a₂ strictly between zero and one.
Summation proves strictness. The same formula divided by u−v
extends continuously and positively to u=v>0 after summation.
By differentiating the swap difference at equality, this gives
∂₀G−∂₁G<0 there.

For H, the prefix consisting of the root edge to rank 2 has t=1.
Its direct rank-0 weight per unit w is uv/[r+u(1−v)], which
increases under the swap. The rank-1 edge has zero weight here.
Thus a proof of SWAP-H needs cancellation between prefixes.
The sign of the full odds change remains open.

Run `python3 -B first_pair_gain.py` for nine exact comparisons
against the original tree. The search in §4 retains the earlier
3/125000 floor, covering a wider domain than the current 3/50000.
