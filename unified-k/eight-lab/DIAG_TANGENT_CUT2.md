# DIAG_TANGENT_CUT2 — tangent clearing of the eight-cost cut2 bound

**Status: rigorous algebra and a small exact local certificate; no whole-cube or global welfare claim.**  
**Scope:** `unified-k/eight-lab/`, equal-profit diagonal family only (`m=7` positive costs, eight costs including zero), variables `(a_1,...,a_7,s)`, `x=1-s`. No git, delegation, stationarity gate, off-diagonal, raw-monotonicity, or unrestricted-`gamma_8` claim. Target odds are `K*=204903/45097`, equivalently target welfare `819612/1000000`.

## 1. Result summary

1. **The tangent replacement is valid globally on the open diagonal cube.** For every cut2 summand, replacing `Z_j/(Z_j-B)` by
   `T_ij=1+B(2/E0_ij-(Z_j-B)/E0_ij^2)` gives a weaker lower bound on actual slack. The error is an exact nonnegative square formula; no sign guard is needed for the inequality itself.
2. **The proposed clearing works.** With `G=D_2...D_6`, `Pi_D=prod_{r=1}^7D_r`, and `Q=t Pi_D G`, the cleared expression `N=Q(1-F+cut2_tan)` is a division-free polynomial DAG. The distinct indices `i,j+1,l+1` are exactly what make the denominator multiplicities sufficient.
3. **A small-denominator choice retains the pointwise milestone.** Using best rational approximations to rounded-`CENTER` values with denominator cap 20 gives maximum denominator 17. At rounded `CENTER`, the exact affine root is `4.543610131330378...`, above both `K*` and `K=4.54361`; the exact residuals are positive at both targets.
4. **The exact tensor degree is `(14,14,13,11,9,7,3,15)`.** The tensor has 193,536,000 entries. The existing Bernstein guard is `794991001396181990400`, about `344.77` times `2^61`, so the existing dense `exact_tensor` route rejects it.
5. **A small exact DAG-interval certificate succeeds.** On the closed box of radius `1/100000000` about rounded `CENTER`, four exactly covering tiles certify `N>0` and `Q>0`. The weakest certified lower bound on `1-F+cut2_tan` is approximately `+8.192102840731e-8`. This proves the target welfare strictly inside that small diagonal box only.
6. **The exterior and global boundary case remain open.** Negative tangent factors occur frequently far from `CENTER`; forced/der1 residuals were positive at all tested exterior probes, but no exterior coverage certificate was found or assumed.

## 2. Early proof and conditions

### 2.1 Polynomial edge coefficients and positive denominators

For a root edge `(i,j)`, where `3<=i<=7` and `1<=j<=i-2`, define

```
H_ij = prod_{r=j+1}^{i-1}(1-a_r),
B = B_ij = a_j x(1-H_ij) = W_j(1-H_ij),
E = E_ij = Z_j-B.
```

On the open cube, `0<H_ij<1`, so `0<B<W_j` and

```
E = D_j+W_j-B = D_j+W_j H_ij > D_j > 0.                         (1)
```

Also `q>0`, `D_i>0`, `Z_j>0`, and `M=1-q(1+x sum_i a_i)>0`. Indeed, induction on the hazards gives `q(1+sum_i a_i)<=1`, so `M>=q(1-x)sum_i a_i=q s sum_i a_i>0`. Hence `L_0=d=M/q>0`, and the recurrence gives `L_r>0` for `K>=0`.

The second-generation coefficient has a polynomial form, despite its original `P_l` and `1-a_j` denominators. Put

```
R_lj = prod_{r=l+1}^{j-1}(1-a_r),       z = a_j(1-H_ij).
```

Then, for `1<=l<j`,

```
C_ijl = b_l(t_j(U_i))
      = a_l x [1-R_lj(1-a_j+z)].                                  (2)
```

Indeed, substituting `u=t_j(U_i)` into `b_l(u)=(a_l/P_l)(u-c_l)` and using
`P_j=P_l R_lj(1-a_j)` and `P_{i-1}=P_j H_ij` gives exactly (2). The cutoff lemma gives `c_{j-1}<=u<=c_j`; thus the actual positive-cost second-generation children are precisely `1<=l<j`, with a zero coefficient at an adjacent endpoint. This is the polynomial `C` used in `slack_box.py`.

### 2.2 Tangent lower bound and exact error

Write one cut2 summand as

```
A_ij * Z_j/E,
A_ij = q W_i B/(D_i Z_j)
       [L_{j-1} B/Z_j + sum_{1<=l<j} L_{l-1} C_ijl^2/Z_l^2].       (3)
```

On the open cube `A_ij>=0`. Since `Z_j/E=1+B/E`, choose a constant `E0_ij>0` and define

```
T_ij = 1+B(2/E0_ij-E/E0_ij^2).
```

Convexity of `1/E` on `E>0` gives the global tangent lower bound

```
1/E >= 2/E0_ij-E/E0_ij^2,
1/E-(2/E0_ij-E/E0_ij^2) = (E-E0_ij)^2/(E E0_ij^2) >= 0.          (4)
```

Because `B>=0` and `A_ij>=0`, replacing `Z_j/E` by `T_ij` in (3) gives

```
cut2_tan <= cut2 <= F-S_raw,
1-F+cut2_tan <= 1-S_raw = B_ret-K L_ret.                         (5)
```

Here `B_ret` and `L_ret` are the retained and lost tree weights in the standard telescoping identity. On the open diagonal their defining edge weights are positive, so `L_ret>0` and `B_ret+L_ret>0`.

For each summand the exact error is

```
A_ij Z_j/E-A_ij T_ij
  = A_ij B (E-E0_ij)^2/(E E0_ij^2) >= 0.                         (6)
```

At `E=E0_ij`, (4) and (6) are exact and `T_ij=Z_j/E`. This exactness is at the point where `E=E0_ij`; a rounded `E0` need not equal the value at `CENTER`.

### 2.3 Clearing by `Q=t Pi_D G`

Let `K=k'/t`, `Lambda_r=t q L_r`, and let `H_K=t Pi_D(1-F)` be A1's forced polynomial. Define

```
G = D_2 D_3 ... D_6,
Q = t Pi_D G,
N = Q(1-F+cut2_tan) = H_K G+N_corr.                              (7)
```

On the diagonal, `Z_r=D_{r+1}` for every index occurring in the cut2 terms. In `Pi_D G`, the exponent of `D_r` is

```
1 + 1_{2<=r<=6}.
```

For a first-drop term, the remaining denominator is `D_i D_{j+1}^2`; for a second-generation term it is `D_i D_{j+1} D_{l+1}^2`. The indices `i`, `j+1`, and `l+1` are distinct, and `j+1,l+1` lie in `{2,...,6}`. Thus the available multiplicities are sufficient in every case, including parent `i=7`, where only the single `Pi_D` factor is needed. Equation (2) removes the other apparent survival denominators, and `T_ij` is polynomial because `E=Z_j-B` is polynomial and `E0_ij` is constant. Therefore `N_corr`, and hence `N`, is division-free.

On the open cube `Q>0`. Consequently `N>=0` implies `1-F+cut2_tan>=0`, and (5) gives `B_ret-K L_ret>=0`. The polynomial identity (7), once proved on the open cube, extends to the closed cube as a polynomial identity; this does **not** extend the rational-sign implication to faces where `Q=0`.

### 2.4 Guard handling

The inequality (5) remains valid when `T_ij<0`; no positivity guard is needed for that algebraic inequality. For a nonnegativity certificate, however, a negative term is undesirable. The exact sign guard is

```
T_ij = (E0_ij^2+2 B E0_ij-B E)/E0_ij^2,
T_ij>=0  iff  E0_ij^2+2 B E0_ij-B E>=0.                          (8)
```

On a region where the guard is negative, the original cut2 summand is still nonnegative, so that summand may be dropped. Equivalently, `max(T_ij,0)` is a valid guarded lower factor on a partitioned region. It is piecewise polynomial, not a single global polynomial. Partitioning on (8) or switching to forced/der1 gives other available lower bounds in such regions. A direct proof of the sum can also succeed when some of its terms are negative.

## 3. Choice of `E0_ij` and exact pointwise results

The rounded center in `(a_1,...,a_7,x)` is

```
(0.0476, 0.0598, 0.0692, 0.0761, 0.0813, 0.0858, 0.0898, 0.9167).
```

For each pair, the script computes the exact center value `E_ij` and uses `Fraction.limit_denominator(cap)`. Cap 20 is the smallest tested cap passing both target probes; its maximum actual denominator is 17. Decimal displays below are only displays; all signs, roots, identities, and errors are exact `Fraction` assertions.

| `(i,j)` | center `E_ij` (display) | selected `E0_ij` |
|---|---:|---:|
| (3,1) | 0.124325551784 | 1/8 |
| (4,1) | 0.121486583601 | 1/8 |
| (4,2) | 0.177960128728 | 3/17 |
| (5,1) | 0.118580584589 | 2/17 |
| (5,2) | 0.174077110344 | 3/17 |
| (5,3) | 0.240361767796 | 4/17 |
| (6,1) | 0.115712273061 | 2/17 |
| (6,2) | 0.170244450269 | 1/6 |
| (6,3) | 0.235596922128 | 4/17 |
| (6,4) | 0.309278531269 | 4/13 |
| (7,1) | 0.112931300033 | 1/9 |
| (7,2) | 0.166528492572 | 1/6 |
| (7,3) | 0.230977163374 | 3/13 |
| (7,4) | 0.303779668362 | 3/10 |
| (7,5) | 0.383083322482 | 5/13 |

The exact root for this map lies in

```
[4543610131330/10^12, 4543610131331/10^12]
```

and is approximately `4.543610131330378`. It exceeds `K*` by approximately `4.126496353241e-6` and `K=454361/100000` by approximately `1.313303776774e-7`.

| map | max denominator | root (display) | residual at `K*` | residual at `K=4.54361` |
|---|---:|---:|---:|---:|
| exact center `E0` | very large | 4.543610211082804 | +1.224743183341e-6 | +6.146146806041e-8 |
| cap 10 | 10 | 4.543609855180454 | +1.121114278292e-6 | -4.216744236859e-8 |
| **cap 20 (selected)** | **17** | **4.543610131330378** | **+1.201521485597e-6** | **+3.823976976667e-8** |
| cap 50 | 47 | 4.543610204997869 | +1.222971418934e-6 | +5.968970364759e-8 |
| cap 100 | 97 | 4.543610210905192 | +1.224691467811e-6 | +6.140975252774e-8 |

At rounded `CENTER` and `K*`, the selected map has

```
1-F+cut2_tan = +1.201521485596997e-6,
1-F+cut2     = +1.224743183340731e-6,
1-S_raw      = +2.541777400897479e-6,
cut2-cut2_tan= +2.322169774373447e-8,
min_ij T_ij  = +1.016691867488028.
```

At `K=4.54361`, the corresponding tangent residual is `+3.823976976667427e-8`, the cut2 residual is `+6.146146806041117e-8`, and the tangent error is `+2.322169829373691e-8`. The exact-center map has zero tangent error at rounded `CENTER`, as required by (6).

The cleared identity `N=Q(1-F+cut2_tan)` and the independent rational inequality chain were replayed at rounded and full-precision `CENTER` and three off-center rational profiles. All passed. In addition, all 115 exact points from the completed `diag_margin_search_results.json` were replayed through the tangent expression: none was nonpositive, the smallest tangent residual was approximately `+1.172583008839e-6`, and the largest tangent error was approximately `2.971e-8`. This is a pointwise regression check, not a new global search or minimum proof.

## 4. Tensor degree and Bernstein feasibility

The DAG has 1,376 distinct nodes. Structural degrees are computed recursively by `deg(add)=max`, `deg(mul)=sum`, with constants degree zero and variables degree one. Exact finite differences were then evaluated at two independent rational specializations for every variable. In every case the specialized degree attained the structural upper bound; therefore the generic per-variable degree is exactly that bound (a lower generic degree would force every specialization to have lower degree).

| component | DAG nodes | exact degrees `(a_1,...,a_7,s)` |
|---|---:|---|
| `H_K G` | 280 | (14,12,10,8,6,4,3,13) |
| tangent correction `N_corr` | 1,159 | (14,14,13,11,9,7,3,15) |
| full `N` | 1,376 | **(14,14,13,11,9,7,3,15)** |

At `K=K*`, the correction, not the forced part, drives the degree increase. For full `N`:

```
Bernstein shape       = (15,15,14,12,10,8,4,16)
tensor entries        = 193,536,000
int32 storage alone   = 0.720977783203125 GiB
int64 storage alone   = 1.44195556640625 GiB
prod max binomial     = 794,991,001,396,181,990,400
2^61                  = 2,305,843,009,213,693,952
guard ratio           = 344.772388328... 
```

The existing `exact_tensor` guard therefore rejects the polynomial before conversion. No dense whole-cube Bernstein certificate is claimed. This is an implementation/guard obstruction, not a proof that every possible Bernstein or sparse method is impossible.

## 5. Exact certified tiled box

The successful certificate uses exact rational interval evaluation of the division-free DAG, not floating-point error estimates. Interval multiplication takes the minimum and maximum of all four endpoint products, so dependency only widens the enclosure and cannot invalidate the lower bound.

The parent box is centered at rounded `CENTER` in `(a_1,...,a_7,s)` coordinates:

```
(0.0476, 0.0598, 0.0692, 0.0761, 0.0813, 0.0858, 0.0898, 0.0833),
```

with radius `r=1/100000000` in every coordinate. It is split at the midpoints of `a_1` and `a_2`, producing four leaves; the other six coordinates are not split. Seven nodes were visited. The reload checker proves that the four leaf boxes are exactly the four expected children and hence cover the parent box.

For every leaf, exact interval evaluation gives `N_lo>0` and `Q_lo>0`. Since `N=Q R` with `R=1-F+cut2_tan`,

```
R >= N_lo/Q_hi > 0.
```

The weakest of the four exact lower bounds is approximately

```
min_leaves N_lo/Q_hi = +8.192102840731e-8.
```

The largest displayed `N` interval width is approximately `1.896e-9`; all exact endpoints, widths, bounds, and the full minimizing fraction are in `diag_tangent_cut2_tiles.json` and `diag_tangent_cut2_tile_verification.json`. Four fresh rational replays at leaf midpoints also passed the identity and positivity checks.

By (5), the **true** residual `B_ret-K*L_ret` is positive throughout this parent box at `K*`. Since `L_ret` and `B_ret+L_ret` are positive on this interior box, `B_ret/L_ret>K*`, and equivalently

```
B_ret/(B_ret+L_ret)-K*/(1+K*)
  = (B_ret-K*L_ret)/((B_ret+L_ret)(1+K*)) > 0.
```

Thus the diagonal welfare is strictly above `K*/(1+K*)=819612/1000000` there. This is a local diagonal certificate only. Attempts at radii `10^-3` through `10^-7` were inconclusive within their tile caps, not counterexamples. A separate run at radius `10^-9` certified the unsplit box; the tiny accepted radius reflects DAG interval cancellation and the shallow center margin.

## 6. Boundary faces and near-face checks

The following distinctions are essential:

* **Face `s=1` (`x=0`).** Every `W_i,B,C_ijl` vanishes and every `D_i,Z_j` equals one. At hazard-interior points where the rational expressions are defined, `F=0`, `cut2_tan=0`, and the residual is exactly one. As a polynomial identity on the whole face, including degenerate `q=0` or `d=0` points, `N=Q=t`; the boundary checker asserts this at every tested `s=1` point. At `K*`, `t=45097`.
* **Face `s=0`.** `D_1=s=0`, so `Q=0` identically. The cleared polynomial can have a nonzero face limit while the rational corrected residual diverges. A face value of `N` therefore cannot be used as a rational-residual sign proof on this face.
* **Hazard faces.** `a_i=0` can create tied/degenerate cutoffs; `a_i=1` gives `q=0`; the all-zero-hazard corner has `d=0`. These require separate limit or face arguments, not direct application of the open-cube `Profile` assertions.

Exact diagnostic results for the selected map are:

| check | result |
|---|---|
| representative faces in `boundary_checks` | all `N>=0`; expected zeros on correlated faces; no negative value |
| all 384 combinations of seven hazard corners and `s in {0,1/2,1}` | 320 positive, 64 zero, **0 negative** |
| 2,000 deterministic random face evaluations (500 each on `s=0`, `s=1`, `a_i=0`, `a_i=1`) | **0 negative** |
| 58 exact open profiles approaching faces, with distances down to `10^-8` | **0 nonpositive** tangent residuals |

The near-face scan's smallest displayed tangent residual was `+0.6698825082931`, smallest `E` was approximately `0.01606500983935`, and smallest `q` was `10^-56`; these are observed extrema, not certified global minima. The random and corner scans are diagnostics, not face proofs.

For a global argument, the required chain is to prove the open-cube inequality and then take limits using continuity of the **true** residual `1-S_raw=B_ret-K L_ret`, or to prove each degenerate face separately. That continuity/raw-score identification and the exterior region are not established by this note.

## 7. Exterior guard probes

Thirty-two exact adversarial interior profiles were evaluated at `K*`. Thirty-one had at least one negative `T_ij`, yet all 32 had positive forced, der1, tangent, and true residuals. For example, at the exact profile `a_i=x=999/1000` for all `i`:

```
number of negative T_ij       = 10
min T_ij                      = -27.774956747409824
1-F                           = +1004.9924970867692
1-F+der1                      = +1006.4383438799977
1-F+cut2_tan                  = +1021.7146107033615
1-S_raw                       = +2527.2836107372314
```

Thus negative tangent factors are common far away, but they are not themselves counterexamples. They do show why an unguarded global Bernstein sign proof may fail and why any exterior forced/der1 argument must be certified separately. No such exterior certificate is claimed here.

## 8. Limitations and open steps

1. No whole-open-cube nonnegativity proof for `N` was completed; the dense Bernstein guard fails and only the small box in §5 is certified.
2. No global diagonal milestone, unrestricted `gamma_8`, off-diagonal seller, stationarity, or raw-monotonicity conclusion follows.
3. The cap-20 `E0` values are fixed rational approximations from rounded `CENTER`; they are not exact center denominators. The exact-center map is retained as a zero-error baseline.
4. Negative-guard regions need a partition, dropped terms, or a separately certified forced/der1 exterior. The probes in §7 are not coverage evidence sufficient for a proof.
5. Boundary scans do not replace the true-residual continuity/limit argument or the separate identification of the raw recursion with the clipped canonical score.

## 9. Reproduction and files

From this directory, with assertions enabled and numerical libraries restricted to one thread:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B diag_tangent_cut2.py all --finite
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B diag_tangent_cut2_extra.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B diag_tangent_cut2.py verify
```

The final integrated run completed in 5.04 seconds with peak RSS 30,769,152 bytes on Darwin; the auxiliary run completed in 4.62 seconds with peak RSS 17,874,944 bytes, and the separate verification took 0.13 seconds with peak RSS 19,185,664 bytes. All are far below the 2 GiB limit. The script uses only the standard library for verdicts and writes only `diag_tangent_cut2*` JSON files; shell logs with the same prefix record the runs.

| file | role |
|---|---|
| `diag_tangent_cut2.py` | Exact rational replay, `E0` selection, polynomial DAG identity, degrees, guards, faces, margin replay, interval tiling, and tile verification |
| `diag_tangent_cut2_extra.py` | Reproducible component-degree, corner, random-face, and near-face checks |
| `diag_tangent_cut2_selection.json` | All tested denominator caps, exact selected `E0` map, roots, residuals, and errors |
| `diag_tangent_cut2_identity.json` | Exact cleared-identity and rational replay results |
| `diag_tangent_cut2_degrees.json` | Structural and finite-difference degree/guard measurements |
| `diag_tangent_cut2_boundary.json` | Representative exact face values |
| `diag_tangent_cut2_guard.json` | Exact negative-guard and forced/der1 comparison probes |
| `diag_tangent_cut2_margin_replay.json` | All 115 completed-margin-point tangent replays |
| `diag_tangent_cut2_tiles.json` | Exact four-leaf interval certificate and parent-box bounds |
| `diag_tangent_cut2_tile_verification.json` | Independent coverage/recompute result and exact weakest residual lower bound |
| `diag_tangent_cut2_extra.json` | Auxiliary component and boundary-scan results |
| `diag_tangent_cut2_all.log`, `diag_tangent_cut2_extra.log`, `diag_tangent_cut2_verify.log` | Concise execution records |

## Follow-up

[BERNSTEIN_AXIS.md](BERNSTEIN_AXIS.md) gives the one-axis rounding
method that avoids the common binomial product. It checks the
tangent polynomial on coordinate restrictions with up to five
free variables. The whole eight-dimensional tensor and its
subdivision are still outstanding.
