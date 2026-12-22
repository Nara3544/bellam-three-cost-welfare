# Joint seller–buyer bound at the `[30,32]` seam leaf

## Verdict and certification scope

The 59% figure in [two-cell-buyer/README.md §8](../two-cell-buyer/README.md)
is a **fixed-seller-`g`**, buyer-only diagnostic.  It is not a uniform bound
when the seller is allowed to reoptimize after the buyer atom is chosen.

This note derives and tests a joint bound in the following explicit
finite-cell relaxation `R`:

- the 323 optimize-active cells `i=1725,...,2047`, `N=2048`, at the reported
  `[30,32]` leaf;
- the same cap-midpoint `s_i` and BRIDGE kernel parameters `h_i,e^{s_i/p}` as
  two-cell-buyer §8;
- inherited fixed-point cell parameters converted to exact rationals:
  `W_i=mult_i/U`, `B_i=mult_i*lam_i/U^2`, `P_i=P/U`, and `C_i=cap_i/U`;
- one buyer measure `nu` on the relaxed kernel interval `kappa in [0,1]`,
  with `integral (1+q*kappa)dnu <= J`;
- independent seller gaps `0<=g_i<=C_i`, with no additional cross-cell
  seller constraints; the per-cell slope `min` is also relaxed away, which
  can only make the upper bound more conservative.

The objective of `R` is

```
F(g,nu) = sum_i W_i integral f_i(g_i,kappa) dnu(kappa)
          - sum_i B_i g_i/(P_i-g_i),
f_i(g,kappa) = min(g*K_i(kappa), h_i*(1-K_i(kappa))),
K_i(kappa) = (1-exp(s_i/p)*(1-kappa))_+.
```

**Scope warning.**  “Rigorous” below means a directed certificate for `R`.
This note does not prove that the cap-midpoint finite-cell relaxation `R`
replaces the inherited C++ cell integral, and it does not include the C++
contribution-rounding steps.  The lower atom is feasible in the relaxed
`kappa in [0,1]` problem, not a certified physical buyer at an uncertified
`kappa_max`.  Consequently the leaf-gap figures in §5 are conditional
accounting for `R`, not a new band-level proof or a claim that the original
leaf has been closed.  No inherited file was edited.

## 1. Fixed `g`: one buyer atom

Write `omega(kappa)=1+q*kappa`.  For fixed `g`, the seller penalty is
independent of `nu`, and the buyer part is a linear program over nonnegative
measures with budget `integral omega dnu <= J`.  Since every `f_i` is
nonnegative, the budget can be taken tight.  The LP value is

```
sup_nu sum_i W_i integral f_i(g_i,kappa) dnu(kappa)
  = J max_{kappa in [0,1]} sum_i W_i f_i(g_i,kappa)/omega(kappa).
```

The maximum is attained by the single atom

```
nu = (J/omega(kappa)) delta_kappa.
```

Thus, for fixed `g`, maximizing over the buyer measure is exactly maximizing
over one common `kappa`; no sequence of buyer measures is needed in `R`.

## 2. Interchange suprema and reoptimize each seller gap

Subtracting the seller penalty and interchanging the suprema gives

```
sup_{g,nu} F(g,nu)
  <= sup_{kappa in [0,1]} sum_i phi_i(kappa),
phi_i(kappa) = max_{0<=g<=C_i}
  [min(T_i(kappa)*g, H_i(kappa)) - B_i*g/(P_i-g)],
T_i(kappa) = J*W_i*K_i(kappa)/omega(kappa),
H_i(kappa) = J*W_i*h_i*(1-K_i(kappa))/omega(kappa).
```

For independent cell gaps this is an equality in `R`; if physical seller
regularity or a shared moment constraint restricts the gaps, the displayed
right-hand side is still a uniform upper bound.  Crucially, `B_i*g/(P_i-g)`
is inside `phi_i`: the seller penalty is evaluated at the **same common
`kappa`** as the buyer term, rather than being left at the old fixed `g_used`.

### The capped one-dimensional seller maximum

For `T_i>0` and `H_i>0`, put `g_cross=H_i/T_i` and
`g_bar=min(C_i,g_cross)`.  For `g>g_cross`, the buyer term is constant at
`H_i` while the seller penalty increases, so those points are dominated by
`g_cross`.  It suffices to maximize the concave rising-branch function

```
F_i(g) = T_i*g - B_i*g/(P_i-g),       0<=g<=g_bar.
```

Its derivative is `T_i-B_i*P_i/(P_i-g)^2`.  If the derivative at zero is
nonpositive, the maximum is zero.  Otherwise the unconstrained stationary
point is

```
g_stat = P_i - sqrt(B_i*P_i/T_i),
```

and the constrained maximizer is `min(g_bar,max(0,g_stat))`.  At an interior
stationary point the value has the directed-friendly form

```
F_i(g_stat) = (sqrt(P_i*T_i)-sqrt(B_i))^2.
```

The implementation uses exact rational comparisons to select the zero,
cap/crossing-endpoint, or interior-stationary regime.

## 3. Cellwise directed upper bound on `kappa` intervals

For a rational interval `I=[l,u]`, directed exponential intervals give
`K_i^lo<=K_i(kappa)<=K_i^hi`.  The following are valid upper envelopes:

```
T_i^hi = J^hi W_i^hi K_i^hi/(1+q^lo*l),
H_i^hi = J^hi W_i^hi h_i^hi (1-K_i^lo)/(1+q^lo*l).
```

`phi_i` is nondecreasing in `T_i,H_i,C_i,P_i` and nonincreasing in `B_i`
(on `0<=g<=C_i<P_i`).  Therefore

```
phi_i(kappa) <= Phi_i(T_i^hi,H_i^hi,B_i^lo,P_i^hi,C_i^hi)
                for every kappa in I,
```

where `Phi_i` is the exact capped formula in §2.  The certificate evaluates
that formula with outward-rounded rational arithmetic at scale `2^60`;
exponentials use degree-12 Taylor bounds with a geometric tail, and square
roots use integer-square-root enclosures.  Each cell contribution is rounded
up before summation.

Adaptive bisection maintains a partition of `[0,1]`.  The maximum of the
cellwise interval sums is a global upper bound.  A separate feasible atom and
rounded-down seller gaps give a directed lower bound at a diagnostic
maximizer.  Floats are used only for the diagnostic search and to choose that
point; they do not enter the upper certificate.

## 4. The 323-cell leaf test

The inherited exp-mode replay gives

```
baseline total = 7,894,257 fixed
baseline rhs   = 7,543,903 fixed
baseline gap   =   350,354 fixed
optimize sum   = 1,114,876 fixed (323 cells)
slope sum      = 6,779,381 fixed (1,725 cells).
```

All diagnostic objective values below are in fixed units.  “Separable full”
includes the seller penalty; “joint fixed” holds `g_used` fixed but uses one common
buyer atom; “joint reoptimized” maximizes every `g_i` inside `phi_i` at each
common `kappa`.

| quantity | diagnostic value |
|---|---:|
| separable buyer part at fixed `g_used` | 2,234,466.246092 |
| seller penalty at fixed `g_used` | 1,121,812.580798 |
| separable full at fixed `g_used` | 1,112,653.665294 |
| joint full at fixed `g_used` (`kappa=0.103439216845`) | 905,519.743589 |
| joint full with seller reoptimization (`kappa=0.133238109008`) | 1,028,026.556982 |
| fixed-`g` Gap B | 207,133.921705 |
| giveback from seller reoptimization | 122,506.813392 |
| net reduction, separable fixed to joint reoptimized | 84,627.108313 |

The inherited `mult` weights make the fixed-`g` Gap B `207,133.921705`
(**59.1213%** of 350,354), essentially the §8 eq-12-weight figure
`207,118.082235` (**59.1168%**).  But seller reoptimization gives back
`122,506.813392` fixed (**34.9666%** of the baseline gap).  Hence the old 59%
cannot be quoted as the reduction available after joint seller–buyer
optimization.  The net reduction from the fixed-`g_used` separable full value
is `84,627.108313` fixed (**24.1547%** of the baseline gap).

As an additional check, maximizing each exact per-cell
`rho_i(g)=g*h_i/(A_i*g+(1+q)*h_i)`,
`A_i=1+q*(1-exp(-s_i/p))`, minus its seller penalty gives a separable
reoptimized baseline of `1,112,655.270993` fixed.  The joint reoptimized
value is below it, as required; see `verification_results.json`.

## 5. Actual rigorous versus diagnostic gap

The directed run used 2,370 adaptive refinements and 4,772 evaluated
intervals, stopping at the requested 5-fixed-unit tolerance:

| certificate quantity | fixed units |
|---|---:|
| directed global upper | **1,028,031.554779679** |
| directed feasible lower | 1,028,026.556981398 |
| upper minus lower | **4.997798281** |
| upper minus floating diagnostic | **4.997798125** |
| floating diagnostic minus lower | 0.000000156125 |

The lower-point `kappa` is `0.13323810900848349` (the exact scaled rational
is in `joint_results.json`).  Thus the actual rigorous-versus-diagnostic gap
for the joint reoptimized bound is **4.997798125 fixed**, not a hidden
large interval loss.

For conditional accounting only, replacing the 323-cell optimize sum by the
joint bound while leaving the slope sum and rhs unchanged gives

```
conditional gap = 350,354 + joint_bound - 1,114,876.
```

| accounting value | fixed units |
|---|---:|
| diagnostic conditional leaf gap | 263,504.556982 |
| directed-upper conditional leaf gap | **263,509.554780** |
| diagnostic reduction from inherited optimize sum | 86,849.443018 |
| directed-upper reduction from inherited optimize sum | **86,844.445220** |

The directed-upper reduction is **24.7876%** of the original 350,354 gap.
These last four numbers are conditional on the `R`-replacement accounting
described above; they are not represented as a rigorous modification of the
inherited checker.

## 6. Reproduction and files

```sh
cd unified-k/general-lab/joint-seller-buyer
python3 -B joint_seller_buyer.py \
  --grid 12000 --initial-grid 32 --max-iter 3000 --tol-fixed 5
python3 -B verify_joint.py
```

- [joint_seller_buyer.py](joint_seller_buyer.py) — derivation implementation,
  diagnostic maximization, directed interval certificate, and leaf replay.
  Writes `joint_results.json` only in this directory.
- [verify_joint.py](verify_joint.py) — independent brute-force, interval
  direction, square-root, unquantized-envelope, and separable-dominance
  checks.  Writes `verification_results.json` only in this directory.
- [joint_results.json](joint_results.json) — exact scaled-integer certificate
  values and diagnostic results.
- [verification_results.json](verification_results.json) — results of the
  independent checks; all passed.

No git mutation or delegation was used.
