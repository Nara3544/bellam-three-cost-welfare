# Independent audit of A1 and `a1_diagonal_lower.py`

## Scope and replay limit

I read `A1.md`, `a1_diagonal_lower.py`, `A2.md`, the seven-cost forced-majorant note and checker, and `unified-k/prover/DIAGONAL_TELESCOPING.md`. I used no git actions and no delegation. Per the assignment, I replayed short checks only: T1, T2, exact polynomial/recursion spot checks, small independent Bernstein/rounding checks, and tensor-bound/boundary inspections. **I did not run the full `453/100` subdivision.** Consequently, the reported 881 leaves and maximum depth 42 are not independently confirmed here; the logical conclusion below is conditional on that PASS being reproduced by a sound complete run.

## 1. Exactly what `453/100` would prove

Let `K=453/100`, and write `H_K=q*sum_i W_i*h_K(U_i)`. On the open cube `(a,s) in (0,1)^8`, all `D_i` and `L_8` are positive, and

```
f_i(1-c_i) = q W_i,       S_raw = q sum_i W_i n_raw(U_i).
```

The forced recursion gives `n_raw(v) <= h_K(v)` on the raw domain. This is a comparison with the **unclipped raw** recursion, not an equality with the activated canonical envelope and not a proved comparison `h_K >= n_K` for that envelope. Indeed, `d>0`, `Z_j>0`, and

```
L_0=d,   L_j=(1-a_j)L_{j-1}+a_j K Z_j > 0,
```

so each piece of `h_K` is increasing; the nonnegative recursion coefficients then give the raw comparison inductively, even when the raw base value is negative.

If the cleared polynomial `P_K` is nonnegative on the closed cube, then on the open cube, where `prod D_i>0`,

```
0 <= P_K/(t prod D_i) = 1-H_K,
S_raw <= H_K <= 1,
B_8-K L_8 = 1-S_raw >= 0.
```

Thus, **if the complete certificate PASS is valid**, it proves

```
B_8(a,s)/L_8(a,s) >= 453/100     for every open diagonal point,
K_D^(8) >= 453/100 = 4.53,
 tau_D^(8) >= (453/100)/(1+453/100) = 453/553
             ≈ 0.8191681735985533.
```

This is a non-strict lower bound for the diagonal family and its infimum. It does not prove strict inequality, attainment, a global minimizer location, `gamma_8 >= 453/553`, or any off-diagonal/unrestricted-seller claim.

### Activation and raw versus forced: what is and is not needed

The above algebraic `B/L` inference does **not** require `Ks>=d` or raw monotonicity. Those conditions are the hypotheses used for the stronger identification `n_K=n_raw` (and hence `S=S_raw`) in Theorem 2(2), not hypotheses of the one-sided raw calculation above. A1 §4.2 is therefore correct only in this limited sense; its derivation should state `S_raw` and `n_raw<=h_K` explicitly so that readers do not substitute the activated score.

An exact probe at `a_i=1/10` for all seven hazards, `s=1/10`, and `K=453/100` gave

```
Ks-d = -37075573/4782969000 < 0,
raw base = -37075573/478296900 < 0,
activated base = max(0,K-d/s) = 0.
```

So raw and activated values are genuinely different there. With consistent normalized/unnormalized scaling, the exact 65-node replay at this point had zero node-recursion errors and verified `1-S_raw=B_8-K L_8` exactly; `B_8/L_8≈4.8782586157617365`. The same identity check passed at `a_i=1/2,s=1/100` and `a_i=1/10,s=1/100`, also with `Ks<d`. These checks support the unconditional algebraic identity; they do not establish raw monotonicity or equality with the activated recursion.

## 2. Dimensions, polynomial construction, and arithmetic checks

The dimension count is consistent: `m=7` positive hazards plus `s` gives eight variables, and the tree has 65 nodes. Short replay results were:

| Check | Result |
|---|---|
| `python3 -B a1_tree_check.py` | PASS: 65 distinct values and the stated interval localization |
| `python3 -B a1_telescoping_check.py` | PASS: exact witness identity `1-S_raw=B_8-K L_8=0` |
| `build_diagonal(7,453,100)` | 415,480 monomials; degrees `(9,8,7,6,5,4,3,8)` |
| `exact_tensor` | shape `(10,9,8,7,6,5,4,9)`, 5,443,200 entries |
| Independent rational forced-expression evaluation | Exact match to the sparse polynomial at two interior points, including an inactive-base point |
| Independent small polynomial reference | `exact_tensor` matched on 100 random sparse polynomials in 1–3 variables, including signed coefficients and downward rounding |
| Actual tensor spot checks | Eight selected entries, including extrema and corners, matched independently computed exact Bernstein numerators and rounding |
| Signed de Casteljau checks | 500 random small signed tensors satisfied the expected lower-bound inequalities for both children |

For the actual `453/100` tensor, the scaled coefficient range was

```
[-188961248, 2787734169000].
```

The largest instrumented basis-contraction bound was `3627948486339576`, below `2^63-1`; the final scale was `u=29640980`, and twice the largest absolute scaled coefficient was `5575468338000`, also far below `2^63-1`. All instrumented contraction outputs stayed within their computed row-sum bounds. Thus I found no target-run overflow or dimension mismatch in these checks. This is target-specific evidence, not a proof for arbitrary future inputs.

### Objection O1 — the stated overflow mechanism is not implemented

A1 §3.4, line 131, says conversion uses “object-dtype intermediate arrays … to avoid int64 overflow.” In `a1_diagonal_lower.py:92-105`, `X`, `factors`, and `C` are explicitly `np.int64`, and `np.tensordot` is performed on those int64 arrays. The code instead relies on the manual guards at lines 90-107 and the scaling at line 110. NumPy integer overflow is silent by default; a deliberate int64 addition in this environment wrapped even with `np.seterr(over='raise')`.

The measured headroom above is reassuring for this particular `453/100` build, but A1's description must be corrected. The certificate should not claim object-dtype protection that is absent, and a general no-overflow assertion requires the manual bounds (or an actually object-dtype implementation), not runtime warning flags.

## 3. Boundary and low-`K` objections

### Objection O2 — the `s=0` “zero face” claim is false

A1 §4.5, line 149, says the polynomial vanishes on the `s=0` face and on other boundary faces; §3.3, line 124, uses that assertion to explain the low-`K` behavior. This is contradicted by A1's own polynomial display in §3.2. When `D_1=s=0`, the terms containing `prod_i D_i` vanish, but the `i=1` summand

```
N_1 * prod_{l=2}^7 D_l,       N_1=t q W_1 L_0=t q W_1 d
```

need not vanish. The implementation retains exactly this term through `R[0]` and the final `H` recurrence (`a1_diagonal_lower.py:71,79-83`).

An exact sparse-polynomial evaluation at

```
a_1=...=a_7=1/2,   s=0
```

returned `P_453 = 277875/512 > 0`, not zero. Independently, the boundary limit of the surviving term is

```
t q W_1 d prod_{i=2}^7 D_i
= 100*(1/128)*(1/2)*(247/2)*(45/4)
= 277875/512.
```

The scaled tensor's `s=0` face also had 473,831 nonzero entries (minimum 0, maximum 2,134,150,560,000). Likewise, at `a_1=...=a_7=0,s=7/8`, exact evaluation gave `20588575/524288>0`, so “other boundary faces” are not universally zero either.

Negative Bernstein entries do occur on some `a_i=0` faces (for example, the scaled entry at index `(0,0,0,0,0,0,1,7)` is `-188961248`). Negative coefficients alone are **not** a counterexample to nonnegativity, and exact sampled boundary values were positive. They do, however, disprove an identically-zero-face description and mean that boundary termination cannot be dismissed without the actual subdivision. The open-cube contrapositive remains valid in principle: closed-cube polynomial nonnegativity is sufficient, but raw recursions and family ratios must not be evaluated naively at degenerate boundary points.

### Objection O3 — a depth-limited low-`K` FAIL is not non-monotonicity of the mathematics

A1 §3.3, line 124, calls the provable range “non-monotonic at the low end” because `K=4.0` hits the depth guard. For fixed `t`, the forced recursion is nondecreasing in `K`: the base `K-d/v` has slope 1 in `K`, and all recursive coefficients are nonnegative. Hence `H_K` is nondecreasing and `P_K=t(1-H_K)prod D_i` is nonincreasing in `K` on the open cube. A short exact probe at `a_i=1/10,s=1/10` confirmed `H_4<=H_{453/100}` and `cleared_4>=cleared_{453/100}`.

Therefore, if `P_{453/100}` is nonnegative, the actual polynomial at lower `K` cannot become negative on the open cube. A FAIL at `K=4.0` can reflect the heuristic axis choice, downward rounding, or the depth guard; it is not evidence of a non-monotone mathematical lower-bound range or of a counterexample. The same distinction applies to `454/100`: depth-limit FAIL is not a proof that `4.54` is false or that it is an upper bound.

The causal explanation in A1 line 122—that the gap grows with `m` because the forced majorant becomes looser—is also not established by the presented scan. It should be labeled conjectural or supported by a separate proof.

## 4. Relation to A2 and precise cross-document objections

The coordinate and value conversions are `x=1-s`, `F=B/(B+L)`, and `K=F/(1-F)`. A1's conditional global diagonal bound is `F>=453/553≈0.8191681736`. A2's approximately `0.8196122808638204` enclosure is local to its small box. These are consistent, but A1 does not localize A2's minimizer and A2 does not globalize A1's bound. In particular, a uniform bound below the local incumbent cannot exclude outside-box points between `4.53` and the local value.

* **Objection O4 — A2 uses the wrong A1 threshold.** A2 lines 120, 126, 130, and 132 attribute `K_D^(8)>=227/50=4.54` to A1. A1 lines 117-120 instead report `453/100=4.53` as PASS and `454/100=4.54` as depth-limit FAIL. The script's default `227/50` at `a1_diagonal_lower.py:145-147` is not a passing certificate. The actual K gap to the witness is `0.0136146362329342`, not A2's approximately `0.0036`.
* **Objection O5 — A2's conversion arithmetic is wrong even for its stated 4.54.** A2 line 130 gives `tau_0≈0.819512`; `4.54/(1+4.54)=227/277≈0.8194945848375451`. For A1's actual `4.53`, the value is `453/553≈0.8191681735985533`.
* **Objection O6 — the domains are nested, not disjoint.** A2 line 128 says “domains are disjoint in method.” After `x=1-s`, A2's box is a subset of A1's parameter cube. The accurate distinction is global coarse coverage versus local fine coverage, not disjoint parameter domains.
* **Objection O7 — A2's cross-reference is wrong.** A2 line 134 attributes “No A2.md or B1.md exist” to A1 §4.5. That sentence is in A1 §5, line 155; A1 §4.5 is the boundary-zero limitation.

A2's own acknowledgment that its Hessian result is local and does not bound `gamma_8` is appropriate. Closing the gap requires an outside-box strict comparison against the local incumbent plus the missing fine localization, not merely restating A1's uniform lower bound.

## 5. Replay and presentation objections

* **Objection O8 — listed prerequisite scripts are absent.** A1 §2 lists `a1_build_poly.py` (T3) and `a1_bernstein_check.py` (T4), but neither file exists in `eight-lab`. Thus the stated T1–T4 prerequisite sequence is not replayable as written.
* **Objection O9 — the default target and documented result differ.** The script docstring and lines 145-147 default to `227/50=4.54`, whereas A1's claimed best result and replay command use `453/100=4.53`. Running without arguments therefore does not reproduce the advertised PASS.
* **Replay status:** T1 and T2 passed. The full T5 command `python3 -B a1_diagonal_lower.py 453 100 80` was deliberately not run under the short-check constraint. The 881-leaf/depth-42 row should be treated as unverified by this audit until that complete run and its coverage of both children and all boundary boxes are replayed.

## Bottom line

The forced-majorant algebra supports a conditional global **diagonal** lower bound `K_D^(8)>=453/100` without assuming activation or raw monotonicity. The short checks found consistent dimensions, exact polynomial agreement, and substantial target-specific int64 headroom. They also found definite errors in A1's boundary-zero explanation, its object-dtype overflow description, its low-`K` non-monotonicity interpretation, and A2's attribution and conversion of the A1 threshold. None of these documentation errors alone supplies a counterexample to the conditional `453/100` inequality; equally, the short checks do not independently certify the reported full PASS.
