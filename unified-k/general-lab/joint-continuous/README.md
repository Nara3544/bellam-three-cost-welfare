# Joint seller–buyer bound on actual continuous cells

## Verdict

The finite-cell relaxation `R` in
[joint-seller-buyer/README.md](../joint-seller-buyer/README.md) does **not**
replace the actual continuous-cell problem uniformly over the reported support
block `k=100..109` and its `[30,32]` seam-leaf parameter box.  (The support
block index is distinct from BRIDGE's scalar profit parameter `k` below.)  The
old note's scope warning is correct: its directed certificate applies to 323
cap-midpoint cells at one kernel-parameter point, not to the continuous
integral.

An exact feasible point of the continuous replacement relaxation exceeds the
old directed upper bound.  Table decimals are rounded; `results.json` retains
the exact fractions and scaled integers:

| quantity | fixed units |
|---|---:|
| old finite-`R` directed upper `U_old` | 1,028,031.554779679224 |
| new exact continuous feasible lower `L` | **1,028,056.911383560049** |
| `L - U_old` | **25.356603880825** |
| new directed full-box continuous upper `U` | 1,032,283.539561544908 |
| `U - L` (deliberately coarse upper pilot) | 4,226.628177984859 |

Thus `U_old` is not an upper bound for the continuous replacement relaxation.
This is a directed refutation of the proposed replacement, not merely a float
comparison.  The float search value `1,028,100.0684220799` was used only to
choose the pilot point and is not a certificate.

For the conditional accounting

```
reduction(V) = 100 * (1,114,876 - V) / 350,354,
```

the exact lower and upper give

```
23.574002419968% <= reduction(V_opt) <= 24.780390295655%.
```

The old finite-`R` figure is

```
reduction(U_old) = 24.787627719484%,
```

which is above the exact continuous lower-implied maximum
`24.780390295655%`.  Hence the old **24.7876% conditional diagnostic cannot be
carried over as a uniform continuous-cell full-box guarantee**.

**Scope.**  This is a result about the stated BRIDGE replacement relaxation.
It is conditional on the inherited optimize-active selection, slope/RHS
accounting, and the inherited `PROJECTED_MASS` seller floor used for the
like-for-like comparison.  The buyer coordinate is still relaxed to
`kappa in [0,1]`; the lower atom is not asserted to be a physical buyer at an
uncertified `kappa_max`.  No band-level closure, C++-rounding replacement, or
physical-welfare counterexample is claimed.

## 1. Audit of the finite-`R` note

The old derivation is internally directed **for its explicitly defined `R`**.
In particular, putting the seller penalty inside each capped one-dimensional
maximum is the right direction for that finite problem.  Four steps are not
uniform replacements for the actual continuous cells:

1. **Cap-midpoint kernels.**  The old cell uses one `s_i` at the cap midpoint.
   The actual cell is `s=L y`, `y in [i/N,(i+1)/N]`, with `h(s)`, `D(1+s)`,
   and the positive-part kernel varying throughout the cell.
2. **One gap per finite cell.**  The old `g_i` is constant over the surrogate
   cell.  BRIDGE permits a measurable `g(s)`; pointwise reoptimization can
   give back objective value and must be allowed in an upper relaxation.
3. **One kernel-parameter point.**  The old kernel uses box midpoints and
   `r=0`.  The actual box includes
   ```
   p in [20969373267,20969861837]/10^9,
   k in [430612371,430631494]/10^9,
   r in [0,2195]/10^9,
   L in [388389314,388408202]/10^9.
   ```
   The exact counterexample below uses the upper corner `(p_+,k_+,L_+,r_+)`.
4. **Point weights and positive parts.**  Inherited `mult/lam/cap` values do
   not by themselves envelope continuous `D,h,K` over a cell and the full
   box.  The cap must use the right endpoint, and
   `K_s(kappa)=(1-exp(s/p)(1-kappa))_+` needs a directed interval, including
   its inactive region.

The old lower atom's physical attainability remains a separate open issue;
nothing here repairs that issue.

## 2. Continuous BRIDGE relaxation

Write `theta=(p,k,r,L)` and

```
q = p/(1+r),       J = p*k-L,       delta = p*r/(1+r),
h(s) = p*(exp((L-s)/p)-1),
D(1+s) = (1+s-p*(1-exp(-s/p)))/(1+s)^2.
```

BRIDGE eq. (5) gives `0 <= g(s) <= delta+s < p`.  In buyer kernel coordinates
`kappa=K(1,u)`, the pushforward buyer measure `nu` obeys the BRIDGE §5 budget

```
integral (1+q*kappa) dnu(kappa) <= J.
```

For `z=1+s`, the zero-extended kernel identity is

```
K_s(kappa) = (1-exp(s/p)*(1-kappa))_+.
```

The positive part is exact: below activation it gives the required zero for
buyers not eligible at `z`.  BRIDGE eq. (6) bounds the deficit density by

```
f_s(g,kappa) = min(g*K_s(kappa), h(s)*(1-K_s(kappa))).
```

For a directed lower seller coefficient `sigma`, consider the relaxation

```
V_theta(g,nu;sigma) =
  integral_0^L [ D(1+s) * integral f_s(g(s),kappa) dnu(kappa)
                 - sigma*g(s)/(p-g(s)) ] ds.
```

BRIDGE eq. (9) supplies the unaugmented choice
`sigma <= mu*exp(k)*(1+1/q)`.  For the numerical comparison with the inherited
checker, this note instead uses its full-box `PROJECTED_MASS` lower coefficient
`sigma_lo=lm/U`; that strengthening is explicitly conditional on the inherited
lemma.  Using a lower `sigma` only relaxes the subtracted seller penalty and
therefore preserves the upper-bound direction.

For fixed `g`, put

```
A_g(kappa) = integral_0^L D(1+s) f_s(g(s),kappa) ds.
```

The buyer measure LP is attained by one atom and gives

```
sup_nu integral A_g(kappa) dnu(kappa)
  = J * max_{kappa in [0,1]} A_g(kappa)/(1+q*kappa).
```

Interchanging suprema and allowing pointwise measurable seller gaps yields the
directed bound

```
sup_{g,nu} V_theta(g,nu;sigma)
  <= sup_{kappa in [0,1]} integral_0^L Phi_theta(s,kappa;sigma) ds,
```

where

```
Phi_theta = max_{0<=g<=delta+s} [min(T*g,H) - sigma*g/(p-g)],
T = J*D(1+s)*K_s(kappa)/(1+q*kappa),
H = J*D(1+s)*h(s)*(1-K_s(kappa))/(1+q*kappa).
```

This formulation keeps one buyer atom common to **all** continuous cells and
keeps the seller penalty at the same `kappa`.

## 3. Directed bound over whole cells and the full box

For a normalized subcell `y in [a,b]`, use the union of its positions over the
full `L` box and an upper Jacobian:

```
S = [L_-*a, L_+*b],       width_+ = L_+*(b-a).
```

The implementation uses the following directed envelopes.

### Density and `h`

For `A=p*(1-exp(-s/p))`, we have `0<=A<=s`.  On `S` and the full `p` box,

```
A_lo = p_-*(1-E_hi),       A_hi = min(S_hi, p_+*(1-E_lo)),
N_lo = max(1, 1+S_lo-A_hi), N_hi = 1+S_hi-A_lo,
D_lo = N_lo/(1+S_hi)^2,
D_hi = min(N_hi/(1+S_lo)^2, 1/(1+S_lo)).
```

Here `E_lo,E_hi` are directed bounds for `exp(-s/p)`; the last upper bound also
uses BRIDGE's `D(1+s)<=1/(1+s)`.

With `v=L-s`, `h=v*(exp(v/p)-1)/(v/p)` increases in `v` and decreases in `p`.
The latter follows from `(1-x)*exp(x)<=1` for `x>=0`.  Thus endpoint `v,p`
choices give directed `h_lo,h_hi` without sampling `s`.

### Positive-part kernel, cap, and weights

Directed exponential endpoints give `e_lo<=exp(s/p)<=e_hi`.  On a buyer
interval `kappa in [k_lo,k_hi]`,

```
K_lo = max(0, 1-e_hi*(1-k_lo)),
K_hi = min(1, max(0, 1-e_lo*(1-k_hi))).
```

The full-box directions are

```
J_hi = p_+*k_+-L_-,       q_lo = p_-/(1+r_+),
cap_hi = delta_hi+S_hi,   delta_hi >= p_+*r_+/(1+r_+).
```

The implementation uses the inherited upward-rounded `delta_hi=46029/10^9`.
For every actual point in the subcell and box,

```
T <= T_hi = J_hi*D_hi*K_hi/(1+q_lo*k_lo),
H <= H_hi = J_hi*D_hi*h_hi*(1-K_lo)/(1+q_lo*k_lo).
```

The seller penalty is bounded in the opposite, conservative direction by
`sigma_lo` and `p_+`:

```
-Lambda*g/(p-g) <= -sigma_lo*g/(p_+-g).
```

At this leaf `cap_hi<p_-`, so every relaxed gap is strictly below `p_+`.

### Capped seller maximum and global cover

For `T,H,B,P,C` with `0<=C<P`, define

```
Phi^+(T,H,B,P,C) = max_{0<=g<=C} [min(T*g,H)-B*g/(P-g)].
```

Beyond `H/T`, the buyer term is constant and the penalty increases.  On the
rising branch the objective is concave, with stationary point
`g=P-sqrt(B*P/T)` and interior value `((sqrt(P*T)-sqrt(B))_+)^2`.
Exact rational regime tests select zero, endpoint, or interior regimes;
integer-square-root enclosures round the interior value upward.

Each subcell contribution is rounded up at scale `2^60` after multiplication
by `width_+`.  Adaptive bisection maintains a complete partition of
`kappa in [0,1]`; the maximum interval sum is therefore a directed upper bound
uniform over all actual continuous cells, all measurable gaps and buyer
measures, and the full parameter box.  Cap, buyer density, seller penalty,
Jacobian, and positive-part directions are all included.

For BRIDGE alone, replace `sigma_lo` by the directed Taylor lower bound

```
sigma_bridge_lo = mu * exp_lo(k_-) * (1+(1+r_-)/p_+).
```

The numerical tables here use the stronger inherited `lm/U` solely to make the
comparison with the old note like-for-like.

## 4. Exact feasible lower pilot

The pilot uses the full-box upper corner

```
theta_* = (p_+, k_+, L_+, r_+).
```

It is inside the reported mathematical leaf domain:

```
S = 1+p_+(1+k_+) = 31.000144768840894478,
(1+r_+)*exp(k_+) + p_+*(exp(k_+)-1-k_+) <= 3.79452840204262709 < 5.05,
p_+*(4.05*k_+-1) - 5.05*(1+L_+) = 8.591322616855622636 >= 0,
J = 8.641874729840894478 > 0.
```

The common buyer coordinate is the exact scaled rational

```
kappa_* = 2399649051943311/18014398509481984,
```

with atom mass `J/(1+q*kappa_*)`; the budget equality is exact.  Each of the
323 original cells is split into 128 subcells (41,344 total).  Seller gaps are
constant on each subcell, rounded down to scale `2^60`, and clamped to the
**left** cap so they are feasible throughout the subcell.  Directed lower
`D,h,K` envelopes and a downward-rounded seller penalty give a lower value for
every subcell; each contribution is rounded down before summation.

The resulting exact value is

```
L = 1157489180755666015625/1125899906842624
  = 1028056.91138356004865617165933144860900938510894775390625 fixed.
```

Since `L>U_old`, the old finite `R` cannot upper-bound this continuous
replacement relaxation.  This conclusion does not depend on the coarser upper
pilot's tightness.

## 5. Upper pilot and conditional accounting

The upper run uses the 323 whole original cells, an initial nonuniform
partition with step `1/5000` on `kappa in [0.10,0.15]` and coarse coverage
elsewhere, followed by 200 adaptive bisections.  It evaluates 664 intervals.
The run stops at the iteration cap, **not** at a requested tolerance; the
reported value is nevertheless a valid global upper because every interval in
the final partition covers its share of `[0,1]`.

```
U = 1162247941027517578125/1125899906842624
  = 1032283.53956154490778107657433793065138161182403564453125 fixed.
```

The maximizing recorded interval is
`[27/200,2701/20000]`; `verify_continuous.py` recomputes its scaled integer
exactly.  Combining the bounds with the inherited conditional accounting gives

| bound used | implied reduction statement | percent |
|---|---|---:|
| exact feasible lower `L` | `reduction(V_opt) <= reduction(L)` | **24.780390295655%** |
| directed full-box upper `U` | `reduction(V_opt) >= reduction(U)` | **23.574002419968%** |
| old finite `R` upper `U_old` | old conditional figure | 24.787627719484% |

The upper pilot is intentionally not presented as a tight numerical optimum.
The strict `L>U_old` inequality is the load-bearing replacement result.

## 6. Reproduction and files

```sh
cd unified-k/general-lab/joint-continuous
python3 -B joint_continuous.py --lower-subdivisions 128 --skip-upper
python3 -B run_upper.py --subdivisions 1 --fine-denominator 5000 --max-iter 200
python3 -B verify_continuous.py
```

- [joint_continuous.py](joint_continuous.py) — BRIDGE derivation implementation,
  directed `D/h/K` envelopes, capped seller maximum, float-only diagnostic
  search, exact feasible lower pilot, and adaptive upper certificate.
- [run_upper.py](run_upper.py) — reuses the exact lower in `results.json` and
  refines the full-box upper without rerunning the lower pilot.
- [verify_continuous.py](verify_continuous.py) — independent exponential,
  full-box direction, activation/positive-part, scalar-maximum, domain,
  budget, JSON-arithmetic, accounting, and exact upper-interval replay checks.
- [results.json](results.json) — exact scaled-integer lower/upper values,
  parameter box, diagnostic corner, and conditional accounting.
- [verification.json](verification.json) — all independent checks passed.

All writes are confined to this directory.  Inherited modules are imported
read-only with `python3 -B`.  No git mutation or delegation was used.
