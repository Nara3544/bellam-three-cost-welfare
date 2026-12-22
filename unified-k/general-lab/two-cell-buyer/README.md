# Two-cell buyer dual: exact equality conditions and joint loss at the [30,32] seam

> **Scope.** This note audits
> [shared-cell-budget/README.md](../shared-cell-budget/README.md) under its
> scope correction and settles the open question it leaves: whether one
> buyer measure can achieve the pointwise LP optima of two distinct
> optimize-active cells of the `[30,32]` seam leaf
> `(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)` (exp mode, N=2048, gap
> **350,354** fixed units).  It derives the exact equality conditions from
> BRIDGE §5, shows they fail for every pair of the 323 optimize-active
> cells, and quantifies the rigorous joint loss via a two-cell dual, with
> near-maximizing sequences handled.  All new files are confined to this
> directory.  `decay_valid.py` and `diagnose_cells.py` are imported
> read-only.  No git operation or delegation was used.

## Verdict

1. **The scope correction is correct, and the withdrawn impossibility
   claim is false at the buyer-measure level.**  Seller-`g` compatibility
   and a slack scalar moment budget say nothing about buyer-measure
   attainability: each per-cell `optimize()` value embeds a buyer-measure
   LP whose optimum sits at a **cell-specific buyer point** `κ*_i`.  One
   buyer measure achieves two cells' pointwise LP optima **iff**
   `κ*_i = κ*_j` (exact condition below).  At the leaf this fails for
   **all 52,003 pairs** of distinct optimize-active cells (0 exact
   equalities; minimum `|κ*_i − κ*_j| = 1.7×10⁻⁷` under the primary
   parameter choice).
2. **No common buyer optimizer exists; the joint loss is strictly
   positive and exactly quantified.**  For the primary pair (cells 1725
   and 2047 — the first cap-limited and the last interior optimize-active
   cell) the two-cell dual certifies
   `sup_Q [I₁+I₂] ≤ J·ρ₁₂ < J(ρ₁+ρ₂)` with loss
   `J(ρ₁+ρ₂−ρ₁₂) = 1.01×10⁻⁴` real units (**101,245 fixed**), relative
   loss **0.104%** of the pair's buyer-side sum; across all pairs the
   relative loss ranges from `4.9×10⁻⁷` to **14.1%**.  All load-bearing
   inequalities are re-verified in directed rational arithmetic
   (`verify_two_cell.py`, Taylor exp bounds, no floats).
3. **BRIDGE eq (7)'s per-cell bound is never tight for `s > 0` (Gap A).**
   The exact per-cell buyer-LP value is `J·ρ` with
   `ρ = gh/(Ag+(1+q)h)`, `A = 1+q(1−e^{−s/p})`, strictly below BRIDGE's
   `J·M`, `M = hg/(g+(1+q)h)` (which uses `A = 1`), by the factor
   `(1+qK*)/(1+qκ*)` — 6–12% per optimize-active cell at the leaf
   (`ρ/M ∈ [0.876, 0.940]` over all 323 cells).  Numerically the
   inherited code's `β·d_val·g/(d_val+g)` matches `J·ρ` (not `J·M`)
   to within 0.2% on sampled cells 1725–2005 (up to 4.8% at the last
   interior cell 2047, where `h(s) ≈ 10⁻⁴` and the cell-representative
   choice matters relatively), i.e. the code already captures Gap A per
   cell through the `d_val` deflation; what it does **not** capture is
   Gap B (below).
4. **Full-block magnitude (extension beyond the two-cell core).**  Over
   all 323 optimize-active cells with BRIDGE eq-12 weights
   `w_i = ds·D(1+s_i)` at the README's compatible seller choice
   `g_used = min(g*_i, cap_i)`: sum of per-cell buyer-LP optima
   `B_sep = 2.234×10⁻³` real vs joint buyer dual `B_joint = 2.027×10⁻³`,
   a Gap-B overcount of **2.07×10⁻⁴ real = 207,118 fixed = 59% of the
   remaining gap 350,354** (Gap A + B together: 428,841 fixed = 122% of
   the gap, measured against BRIDGE eq-12 as written).  This refutes the
   original "no joint dual bound can reduce the gap" verdict; whether the
   full joint problem (re-optimizing `g` together with `Q`, with the
   slope-min and fixed-point surrogates) closes the leaf is out of scope.

## 1. Audit of shared-cell-budget/README.md

| README claim | Verdict |
|---|---|
| Scope correction (fixed relaxation only; simultaneous attainability by one buyer measure not established; impossibility claim withdrawn) | **Confirmed and now quantified** (§§3–6). |
| Claim 1: per-cell `g*` maximizers mutually compatible via one seller `g(·)` | Seller-side only; not disputed here. It does not imply joint attainability of the per-cell **values**, because each value embeds a buyer LP optimum at a cell-specific buyer point `κ*_i` (§3). |
| Claim 2: moment budget (eq 9) slack, Lagrangian multiplier `λ* = 0` | Correct for the scalar `g`-moment constraint, but irrelevant to the buyer-measure budget `b + q∫K(1,u)dQ ≤ J`, which is shared across cells through the kernel identity. `verify_exact.py` Test 3 only covers seller-side constraints `Σw_i·h(g_i) ≤ B`. |
| Claim 3: kernel coupling already exploited by WINDOW | WINDOW exploits kernel decay on the **slope** side (`Z(s)`); startup-jumps §3.3/§4(d) states the optimize-active cells are not affected by K-decay. The buyer side of `optimize()` is exactly where the residual coupling lives (this note). |
| Claim 4: buyer budget "already in the `J·h·g/(g+(1+q)h)` form … no residual buyer-measure coupling left to exploit" | **Incorrect in two ways.** (a) The code's `d_val` is deflated relative to `(1+q)h`: numerically `β·d_val·g/(d_val+g) ≈ J·ρ(g)` (exact per-cell buyer-LP value, within 0.2% on sampled cells except the last tiny-`h` ones), 6–11% **below** BRIDGE eq-7's `J·M(g)` — the code already captures Gap A per cell via the sound surrogate `a/(P+a) ≤ 1−e^{−s/p}` (verified directed, §7). (b) Even at the exact per-cell LP level, the per-cell optima sit at cell-specific `κ*_i`; the cross-cell coupling (one `Q`, one budget `J`) is not captured — Gap B, quantified in §5–6. |
| Claim 5: WINDOW / INITIAL_RATIO act on disjoint cell sets | Not affected by this note. |
| Original verdict: "no joint dual bound coupling `optimize()` across cells … can reduce the gap 350,354" | **Withdrawn (per the scope correction) and refuted here**: the two-cell dual gives strict improvements, exactly quantified (§5); the full-block Gap B is 59% of the gap (§8). |
| §3 "core obstruction" table (constraints on `g` only) | The table lists only seller-side constraints; the buyer-measure constraint (one `Q`, one budget, kernel identity across cells) is missing — that omission is the gap the scope correction identifies. |

## 2. Framework: BRIDGE §5 in kernel coordinates

Startup hole `[1,d)`, `L = d−1`, `p = P(1)`, `q = P_0(1)`, `r = p/q−1`,
`J = pk−L`, `h(s) = p(e^{(L−s)/p}−1)`.  On the hole the projected seller
satisfies `Ȳ(1+s) = Ȳ(1)e^{−s/p}`, giving the **exact** kernel identity
(startup-jumps §2.1)

```
K(1+s,u) = 1 − e^{s/p}(1 − K(1,u))   for u > 1+s,     K = 0 for u ≤ 1+s.
```

BRIDGE §5: the low buyer measure `Q` on `[1,t]` (`b = Q([1,t])`) obeys the
budget `b + q∫K(1,u)dQ(u) ≤ J`, and each low's deficit at `z = 1+s` is
bounded by eq (6): `≤ min(g·K(z,u), h(s)(1−K(z,u)))`, with `g = g(z)` the
seller gap.

**Kernel coordinates.** Summarize each buyer by `κ = K(1,u) ∈ [0,1]`.
The pushforward `ν = Q∘K(1,·)^{-1}` turns the budget into
`∫(1+qκ)dν ≤ J`, and the eq-(6) integral into `∫f_s dν` **exactly**
(because `K_s(K(1,u)) = K(1+s,u)` for `u > 1+s` and `0` below), where

```
K_s(κ) = (1 − e^{s/p}(1−κ))₊        (truncated below κ_act = 1−e^{−s/p})
f_s(κ) = min(g·K_s(κ), h·(1−K_s(κ)))     w(κ) = 1+qκ.
```

So every upper bound on `∫f_s dν` over `ν ≥ 0` with `∫w dν ≤ J` is
rigorous for the true deficit of every feasible buyer measure `Q`.  The
only relaxation vs. the true problem is the achievable set
`K(1,[1,t]) = [0, κ_max]` with `κ_max = K(1,t)` **uncertified** at the
leaf (startup-decay-valid §5: no inherited certificate bounds
`Ȳ(t)/Ȳ(1)`); §6 handles this.

## 3. Per-cell buyer LP: exact solution and Gap A

For a cell at `s` with gap `g`:

```
sup_{ν≥0, ∫w dν ≤ J} ∫f_s dν  =  J·ρ,     ρ = max_{κ∈[0,1]} f_s(κ)/w(κ).
```

`f_s` is unimodal in `κ` (rising branch `gK_s`, falling branch
`h(1−K_s)`, crossing at `K_s = K* = h/(g+h)`, i.e. at
`κ* = 1−e^{−s/p}(1−K*)`), and the ratio `R = f_s/w` is **strictly**
increasing on the rising branch (derivative
`g(e^{s/p}(1+q)−q)/(1+qκ)² > 0` since `e^{s/p} > 1`) and strictly
decreasing on the falling branch (derivative
`−he^{s/p}(1+q)/(1+qκ)² < 0`).  Hence the maximum is **uniquely** at
`κ*`, with closed form

```
ρ(g) = g·h / (A·g + (1+q)·h),     A = 1 + q(1−e^{−s/p}),
```

attained by the single-atom measure `ν* = (J/w(κ*))·δ_{κ*}` (budget
exactly tight; verified numerically: mass·w = J, value = J·ρ).

**Gap A (BRIDGE eq-7 slack).**  BRIDGE's eq (7) uses
`M = hg/(g+(1+q)h)` — the same formula with `A = 1`, i.e. it replaces the
budget weight `1+qK(1,u)` by `1+qK(z,u)`, paying the conversion
`K(z,u) ≤ K(1,u)`.  That conversion is **strict** for `s > 0`
(`K(1,u) = 1` would require `u ≥ S`, excluded for lows since `t < S`), so

```
ρ/M = (1+qK*)/(1+qκ*)  <  1   strictly for every s > 0.
```

At the leaf every optimize-active cell has `s ≥ 0.327`, and
`ρ/M ∈ [0.876, 0.940]` — BRIDGE eq (7)'s per-cell bound overstates the
exact per-cell buyer-LP value by 6–12%.  (Directed verification V2.)

## 4. Two cells: exact equality conditions and the common optimizer

Cells `i < j` (`s_i < s_j`), gaps `g_i, g_j` fixed (the README's
compatible seller choice `g_used = min(g*_i, cap_i)`).  Because each
per-cell ratio has a **unique** maximizer `κ*_c` and the budget must be
tight, one buyer measure `ν` attains both per-cell suprema `Jρ_i`, `Jρ_j`
**iff**

```
κ*_i = κ*_j
⟺  e^{(s_j−s_i)/p} = (1−K*_j)/(1−K*_i) = [g_j/(g_j+h_j)] / [g_i/(g_i+h_i)]
```

— i.e. the kernel identity transported from cell `i` to cell `j` must map
one cell's pointwise-optimal kernel value exactly onto the other's.
**If** it holds, the common buyer optimizer is the single atom

```
ν* = (J / (1+qκ*)) · δ_{κ*},     κ* = κ*_i = κ*_j,
```

a buyer of level `u*` with `K(1,u*) = κ*` (exists in level coordinates iff
`κ* ≤ κ_max`), mass `J/(1+qκ*)`, budget exactly tight, achieving
`I_i = Jρ_i` and `I_j = Jρ_j` simultaneously.

**At the leaf the condition fails.**  Primary pair — cell **1725**
(first optimize-active, cap-limited, `g = cap = 0.327291`) and cell
**2047** (last, interior, `g = g* = 0.001088`):

| quantity | cell 1725 | cell 2047 |
|---|---:|---:|
| `s` | 0.327245 | 0.388313 |
| `g` | 0.327291 (cap) | 0.001088 (interior) |
| `h = h(s)` | 0.061243 | 0.000085 |
| `K* = h/(g+h)` | 0.157625 | 0.072743 |
| `κ*` | 0.170669 | 0.089755 |
| `ρ` | 0.0112668 | 0.0000275 |
| `M` (BRIDGE eq 7) | 0.0119826 | 0.0000314 |
| `ρ/M` (Gap A) | 0.9403 | 0.8762 |

Equality condition: `κ*_2047 − κ*_1725 = −0.0809 ≠ 0`; in ratio form
`e^{(s_j−s_i)/p} = 1.00292` vs `(1−K*_j)/(1−K*_i) = 1.10077`.  So **no
common buyer optimizer exists** for this pair, and the else-branch
(quantify the loss) applies.  Surveying all `C(323,2) = 52,003` pairs
(primary parameter choice): **0** satisfy the condition exactly; minimum
`|κ*_i−κ*_j| = 1.7×10⁻⁷` (pair 2031/2038, both interior — see §6 for the
parameter-sensitivity caveat); the primary pair's separation is
`≥ 7.6×10⁻⁴` under every parameter variant tested (§6).

## 5. Two-cell dual: exact joint loss

The joint problem `sup_ν ∫(f_i+f_j)dν` s.t. `∫w dν ≤ J` has value
`J·ρ₁₂` with `ρ₁₂ = max_κ (f_i+f_j)/w`.  On each interval between the
breakpoints `{0, κ_act_i, κ_act_j, κ*_i, κ*_j, 1}` both `f`'s are linear
in `κ`, so the ratio is Möbius, hence monotone — **the maximum is attained
at a breakpoint**, an exact finite computation.  The dual certificate is:
any `λ` with `λ·w(κ) ≥ f_i(κ)+f_j(κ)` for all `κ` gives
`sup ≤ λJ`; the optimal `λ* = ρ₁₂`.  The joint loss (Gap B) is

```
J·(ρ_i + ρ_j − ρ₁₂)  ≥  0,   = 0 iff the §4 equality condition holds.
```

Primary pair (1725, 2047): `ρ₁₂ = 0.0112826` (argmax at
`κ = κ*_1725 = 0.170669`), so

```
loss = J(ρ_i+ρ_j−ρ₁₂) = 1.0125×10⁻⁴ real = 101,245 fixed units
relative loss = 0.104% of the pair's buyer-side sum J(ρ_i+ρ_j)
BRIDGE-eq-7-level loss J(M_i+M_j−ρ₁₂) = 6.32×10⁻³ real (Gap A + B)
eq-12-weighted variant (w_c = ds·D_c): relative loss 9.5×10⁻⁴.
```

Other pairs: adjacent cap pair (1725,1726) rel. loss 0.044%; worst pair
(1725,1943) rel. loss **14.1%** (`J·loss = 2.12×10⁻²`); near-miss pair
(2031,2038) rel. loss `4.9×10⁻⁷`.  All-pairs range: `4.9×10⁻⁷` to
`14.1%`, always strictly positive.

**Directed verification** (`verify_two_cell.py`, exact `Fraction`
interval arithmetic, Taylor exp bounds degree 30, rational sqrt bounds,
certificate slack `δ = 10⁻¹²`; no floats): for the primary pair under
three cell-representative variants (`capmid`, `lmid`, `left`):

| variant | `κ*` separation (directed) | certified `J·loss ≥` |
|---|---:|---:|
| capmid | 8.09×10⁻² | 1.0125×10⁻⁴ |
| lmid | 6.65×10⁻² | 9.20×10⁻⁵ |
| left | 7.59×10⁻⁴ | 1.40×10⁻⁶ |

plus per-cell dual certificates `λ_i·w ≥ f_i` on every piece (V3),
per-cell lower bounds by point evaluation (V4), the joint certificate
`λ·w ≥ f_i+f_j` on every piece (V5), Gap-A positivity `M^lo > ρ^hi` (V2),
and the near-miss pair under capmid: separation `≥ 1.67×10⁻⁷`,
`J·loss ≥ 6.34×10⁻⁹` (V1/V6) — positive despite being tiny.

## 6. Near-maximizing sequences

**(NM1) Attainment in the kernel-coordinate relaxation.**  Per-cell and
joint suprema are attained by single atoms (`ν*_c = (J/w(κ*_c))δ_{κ*_c}`,
`ν*_₁₂ = (J/w(κ̂))δ_{κ̂}`); no sequences are needed in the relaxation.
Verified: mass·w = J and value = J·ρ exactly (see
`per_cell_optimal_measures` in `two_cell_results.json`).

**(NM2) True-problem boundary `κ_max`.**  The true achievable set is
`[0, κ_max]`, `κ_max = K(1,t)` uncertified at the leaf.  For any
`κ_max`: the per-cell bound-sup is `J·max_{κ≤κ_max} R_c(κ)` (at the
boundary `κ_max` if `κ_max < κ*_c`, since `R_c` increases below `κ*_c`),
attained by an atom at `u = t` if admissible, otherwise approached by
`u⁽ⁿ⁾ ↑ t`.  Either way, for **every** feasible sequence `ν⁽ⁿ⁾`:

```
limsup_n I_c(ν⁽ⁿ⁾)        ≤ J·max_{κ≤κ_max} R_c(κ)  ≤ J·ρ_c,
limsup_n [I_i+I_j](ν⁽ⁿ⁾)  ≤ J·max_{κ≤κ_max} R₁₂(κ)  ≤ J·ρ₁₂ < J(ρ_i+ρ_j),
```

so the joint-loss bound holds uniformly over `κ_max` and over
near-maximizing sequences.

**(NM3) Tradeoff modulus — you cannot near-maximize both.**  For the
primary pair, serving cell 1725 at its exact optimum yields cell 2047 only
`R_j(κ*_i)/ρ_j = 57.3%` of its optimum (and vice versa 76.0%).  Quantitatively,
for any feasible `ν`, `δ > 0`, `ε > 0`: if `I_i(ν) ≥ J(ρ_i−ε)` then the
`ν`-mass outside `|κ−κ*_i| ≤ δ` is at most `εJ/m_i(δ)` with the exact
modulus `m_i(δ) = ρ_i − max(R_i(κ*_i−δ), R_i(κ*_i+δ))` (unimodality), and
`I_j(ν) ≤ J·W_j(δ) + ρ_j·εJ/m_i(δ)` with
`W_j(δ) = max_{|κ−κ*_i|≤δ} R_j(κ)`.  As `ε,δ → 0` this converges to
`I_j ≤ J·R_j(κ*_i) < Jρ_j`.  Computed values (`two_cell_results.json` →
`tradeoff`): `m_i(10⁻⁴) = 2.1×10⁻⁶`, `W_j(10⁻⁴) = 1.576×10⁻⁵` vs
`ρ_j = 2.75×10⁻⁵`.

**(NM4) Near-miss pairs and parameter sensitivity.**  Interior-interior
pairs can come very close to the equality condition: under the primary
(`capmid`) choice the closest pair (2031,2038) has
`|κ*_i−κ*_j| = 1.7×10⁻⁷` and rel. loss `4.9×10⁻⁷`; under the `left`
variant some pair reaches `1.0×10⁻⁹` (rel. loss `3.1×10⁻⁹`).  The
near-miss residual is **within parameter noise** (its sign flips across
the variants in `robustness_check.py`), so it is reported as a
parameter-choice-dependent near-miss, not a robust phenomenon; the
directed certificate for it is stated under the `capmid` choice only.
What is robust across all 8 variants tested: the equality condition fails
for every pair examined, and the joint loss is strictly positive for
every pair (primary pair separation `≥ 7.6×10⁻⁴` everywhere).  This is
exactly the near-maximizing regime: sequences can approach joint
optimality arbitrarily closely for such pairs, but exact common
optimality never occurs, and the two-cell dual bounds the limsup.

## 7. Code-mapping observation (audit of README claim 4a)

The inherited `optimize()` buyer term is **not** BRIDGE eq-7's `J·M(g)`.
Numerically at the leaf (60-digit Decimal, `two_cell_results.json` →
`code_mapping`):

- `β_code = 0.39335303` vs `J/(1+q) = 0.39334223` (agree to 4 decimals,
  relative difference 2.7×10⁻⁵);
- `code buyer term / (J·ρ(g_used)) ∈ [1.0005, 1.0016]` on sampled cells
  1725–2005 (cap and mid-interior), rising to 1.048 at the last cell
  2047 where `h(s) ≈ 10⁻⁴` and the cell-representative choice (cap
  midpoint vs the code's left-endpoint-based `h`) matters relatively;
  `/ (J·M(g_used)) ∈ [0.886, 0.941]` — the code's per-cell buyer term
  **is** (to within 0.2% except the last tiny-`h` cells) the exact
  per-cell buyer-LP value `J·ρ(g)`, i.e. the code already deflates
  `d_val` by the kernel factor;
- the deflation surrogate is sound and directed-verified (V7):
  `a/(P+a) ≤ 1−e^{−s/p}` (which follows from `e^x ≥ 1+x`) and
  `A_code = 1+q_hi·a/(P+a) ≤ A_exact = 1+q(1−e^{−s/p})` at all 9 sampled
  cells;
- the eq-12 weight `w_i = ds·D(1+s_i)` reproduces the code's `mult`
  (cell 1725: `1.0793×10⁻⁴` vs code `1.0794×10⁻⁴`).

So the README's description of what `optimize()` computes is inaccurate
in the code's favor per cell (Gap A is already captured), but its
conclusion ("no residual buyer-measure coupling") is wrong: Gap B — one
buyer measure, one budget, across cells — is exactly what the per-cell
`optimize()` calls leave on the table (§5, §8).  The exact provenance of
`d_val` lives in the inherited checker (startup-jumps / FINITE_GAP) and
is out of scope here; the mapping above is numerical evidence, not a
re-derivation.

## 8. Full-block extension (beyond the two-cell core)

Same breakpoint method over all 323 optimize-active cells with eq-12
weights `w_i = ds·D(1+s_i)` at the README's `g_used` (648 breakpoints;
`two_cell_results.json` → `full_block`):

| quantity | real units | fixed units |
|---|---:|---:|
| `B_sep` = Σ w_i·J·ρ_i (per-cell buyer optima, ρ-level) | 2.2343×10⁻³ | 2,234,293 |
| `B_sep` at BRIDGE eq-7 level (M-level) | 2.4560×10⁻³ | 2,456,016 |
| `B_joint` = J·max_κ Σ w_i f_i(κ)/w(κ) (argmax κ = 0.10344) | 2.0272×10⁻³ | 2,027,175 |
| **Gap B** = `B_sep(ρ) − B_joint` | **2.0712×10⁻⁴** | **207,118 = 59.1% of gap 350,354** |
| Gap A + B = `B_sep(M) − B_joint` | 4.2884×10⁻⁴ | 428,841 = 122% of gap |

Caveats: buyer part only (the code's `val_opt` also subtracts the seller
moment cost `λg/(P−g)` and takes `min` with the slope bound — its
optimize-active sum is 1,114,876 fixed, and `B_sep(ρ)` is 2.00× that
because it is the buyer part before seller costs); at the README's fixed
`g_used`, not re-optimized jointly with `Q`; BRIDGE-level parameters
(box midpoints, `r = 0`), not the code's fixed-point surrogates.  The
statement established is: the per-cell sum overcounts the joint buyer
optimum by a strictly positive, exactly computable amount of the same
order as the remaining gap — the impossibility verdict is refuted and
the joint buyer dual is a quantified, open avenue.

## 9. Reproduction

```sh
cd unified-k/general-lab/two-cell-buyer

python3 -B two_cell_buyer.py      # main analysis (60-digit Decimal);
                                  # writes two_cell_results.json
python3 -B verify_two_cell.py     # directed rational verification
                                  # (Fraction/Taylor, no floats);
                                  # writes verify_results.json
python3 -B robustness_check.py    # parameter-variant robustness table
```

`two_cell_buyer.py` and `verify_two_cell.py` import `decay_valid.py`
(read-only) from `../startup-decay-valid/` and `diagnose_cells.py`
(read-only) from `../shared-cell-budget/`.

## 10. Files

- [README.md](README.md) — this note.
- [two_cell_buyer.py](two_cell_buyer.py) — framework implementation:
  cell extraction, per-cell LP (closed form + breakpoint max), two-cell
  equality conditions, common-optimizer construction, two-cell dual with
  breakpoint-exact `ρ₁₂`, tradeoff moduli, all-pairs survey, full-block
  extension, code-mapping check.  Writes `two_cell_results.json`.
- [verify_two_cell.py](verify_two_cell.py) — directed rational
  verification (V1–V7) of the equality-condition failure, Gap A, per-cell
  and joint dual certificates, and the positive joint loss, under three
  cell-representative variants; plus the code-surrogate inequality.
  Writes `verify_results.json`.
- [robustness_check.py](robustness_check.py) — Decimal robustness of the
  pair conclusions across 8 parameter variants (cell representative ×
  leaf corner).
- [two_cell_results.json](two_cell_results.json),
  [verify_results.json](verify_results.json) — machine-readable results.

## 11. Certification scope

Only the reported seam leaf was analyzed (N=2048, exp mode; leaf box
midpoints for `p, k, L`, `r = 0` pinned, `q = p`, `J = pk−L`; cell
representative `s_i` = the code's cap midpoint, with `lmid`/`left`
variants checked).  Seller gaps `g_i` are the README's own compatible
choice `min(g*_i, cap_i)` (cap cells exact fixed-point; interior cells
60-digit Decimal from the exact fixed-point `optimize()` parameters).
`exp` enters through `h(s)`, `e^{±s/p}`: reported values are 60-digit
Decimal; all load-bearing inequalities (equality-condition failure, Gap A,
dual certificates, loss positivity, surrogate inequality) are
additionally verified in directed rational arithmetic.  The achievable
buyer set `[0, κ_max]` is relaxed to `[0,1]` (sound for upper bounds;
§6 NM2 handles the boundary).  No band-level claim is made; the full-block
numbers of §8 are BRIDGE-level extensions beyond the two-cell core, at
fixed seller `g_used`, buyer part only.
