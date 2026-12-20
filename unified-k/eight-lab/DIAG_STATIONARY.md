# DIAG_STATIONARY — Interior minimizing-diagonal reduction at the eight-cost milestone

**Status.** A rigorous stationary-candidate reduction and an exact scalar domain certificate are proved below. The full eight-dimensional stationary cover is **not** proved. Short interval pilots did not add coverage beyond DIAG_BRIDGE's direct Taylor checker in the tested boxes; the remaining obstruction is named in §7.

**Scope.** Only the equal-profit diagonal family with seven positive hazards is addressed. This is not a proof about off-diagonal sellers, unrestricted `γ₈`, or adverse-tie perturbations. No git or delegation was used.

## 1. Result and logical reduction

Put

```
τ* = 204903/250000 = 0.819612,       K* = τ*/(1-τ*) = 204903/45097.
F = B/(B+L),                         K = B/L = F/(1-F).
```

Suppose some open-cube diagonal has `F < τ*`. Then `K_D^(8) < K*`. By the interior-attainment theorem in [PREFIX_REDUCTION.md](../prover/PREFIX_REDUCTION.md) Theorem 1, relying on [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md), the diagonal infimum is attained at an interior point `z*`, its minimizing set is compact, and every interior stationary point satisfies strict activation. At `z*`:

```
F(z*) < τ*,       K(z*) < K*,       ∇F(z*) = 0.
```

Consequently, a sufficient way to prove the diagonal milestone is to exclude **stationary sub-milestone candidates**, rather than to certify the residual pointwise on every box.

The exact scalar certificate in §5 gives the following explicit necessary domain for such a `z*=(a₁,…,a₇,x)`:

```
A := Σaᵢ ∈ [139/512, 719/512]
           = [0.271484375, 1.404296875],

r := (1-x)/x ∈ [9/1024, 73/64]
           = [0.0087890625, 1.140625],

x = 1/(1+r) ∈ [64/137, 1024/1033]
           ≈ [0.467153284672, 0.991287512101],

q := ∏(1-aᵢ) > 47703245824/407648986119
           ≈ 0.117020396097,

aᵢ < 359945740295/407648986119
           ≈ 0.882979603903       for every i.
```

It also gives the denominator margin `1-x ≥ 9/1033 ≈ 0.008712487899`.

The two exact necessary equations derived in §§3–4 are `E_r=0` (scale) and `E₇=0` (last hazard). Thus the usable closing condition is:

> **Reduction R.** If every point in the above explicit domain with `F < τ*` has `E_r ≠ 0` or `E₇ ≠ 0`, then no diagonal point has `F < τ*`.

This is an exclusion at a hypothetical **global minimizing diagonal**. It is not a sufficient inequality for all diagonal sellers. A nonzero gradient box excludes a stationary candidate; by itself it does not prove `F ≥ τ*` throughout that box. A value certificate `F_lo ≥ τ*` does prove pointwise safety. A complete stationarity proof may use the former only together with interior attainment and a complete domain cover.

## 2. Coordinates and exact family estimates

Write `s=1-x`, `r=s/x`, `P₀=1`, `Pᵢ=∏_{j≤i}(1-a_j)`, `q=P₇`, and `A=Σaᵢ`. Define

```
C = (1+r)/q,
δ = (1+r)(1/q-1)-A = d_s/x,       d_s = 1/q-1-xA = M/q,
G = (1+r)L/q,
H = Σ_{v nonroot} w_v,
K = (C+δH)/G.
```

The threshold-tree estimates proved in [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md) §1 give

```
A ≤ G ≤ A+A²/4,       δ ≥ A²/2,
1/q ≥ 1+A,             1/q ≥ exp(A).
```

Strict activation `d_s < Ks` is equivalent to `δ < Kr`. At a point's own odds, `KG=C+δH`, so `C ≤ KG`; here `δ>0` and `H>0`.

For the raw score at fixed comparison odds `K`,

```
S_raw = 1-B+KL.
```

At a point's own odds `K=B/L`, this gives `S_raw=1`. The actual nonroot tree weights are `w_v`, and `n(v)` denotes the raw score at node `v`.

## 3. Scale stationarity

Let `T=S_raw/(qx)`. Since `x=1/(1+r)`, unfolding the raw recursion in the radial coordinate gives

```
∂T/∂r = Σ_{v nonroot} w_v [K-n(v)-(1/q-1)].
```

At own odds and radial stationarity, `S_raw=1` and `∂S_raw/∂r=0` imply `∂T/∂r=1/q`. Therefore the exact scale residual is

```
E_r := H + Σ_{v nonroot} w_v(K-n(v)) - (1+H)/q
     = ∂T/∂r - 1/q = 0.
```

At own odds one also has the useful identity ` ∂S_raw/∂r = qx E_r `. Since `F=K/(1+K)` and `dr/dx=-x²`, exact differentiation gives

```
E_r = L(1+K)² (x/q) ∂F/∂x.
```

The multiplier is positive on the open cube, so `E_r=0` is exactly the scale-gradient equation `∂F/∂x=0`.

## 4. Last-hazard stationarity

Let `b=a₇`, `U₇=1-P₆x`, and `N=n_raw(U₇)`. Vary `b` at fixed `K`, `x`, and the other hazards. Then

```
dq/db = -q/(1-b),
∂d_s/∂b = 1/[q(1-b)]-x,
∂S_raw/∂b = -S_raw/(1-b) + qxN - qH ∂d_s/∂b.
```

At own odds `S_raw=1`, so the exact last-hazard residual is

```
E₇ := qx(N+H) - (1+H)/(1-b) = ∂S_raw/∂b.
```

Thus an interior minimizing diagonal satisfies

```
E₇ = 0       ⇔       N+H = (1+H)/(qx(1-b)).
```

Its relation to the ordinary objective gradient is

```
E₇ = -L(1+K)² ∂F/∂b.
```

This is a **hazard** derivative with `da₇/db=1`. It must not be confused with the transverse switch adjoint `J₇` in [LAST_SIGN.md](../wave3/teamB_localization/LAST_SIGN.md) or [HAZARD_ROWS.md](../wave3/teamB_localization/HAZARD_ROWS.md). The replay uses a direct dual-number hazard variation, not `verify_switch.differentiate`, which differentiates a switch coordinate.

## 5. Exact scalar domain certificate

All bounds in this section apply at a hypothetical interior stationary minimizer with own odds `K<K*`.

### 5.1 Initial analytic bounds

1. ** `A>1/4`.** From `1+A ≤ C < K*(A+A²/4)`, the function
   `f_K(A)=K(A+A²/4)-(1+A)` must be positive. For `K<91/20` and `0<A≤1/4`,
   `f_K(A)<f_{91/20}(A)`. The latter is convex, with endpoint values
   `f(0)=-1` and `f(1/4)=-53/1280`, so it is negative throughout the interval.

2. ** `A<7/4`.** Strict activation and `1/q≥exp(A)` imply
   
   ```
   (1+r)(exp(A)-1)-A < Kr.
   ```
   
   If `exp(A)≥K+1`, the left side minus `Kr` is
   `exp(A)-1-A + r(exp(A)-1-K) > 0`, a contradiction. Hence
   `exp(A)<K+1<K*+1<exp(7/4)`; the last inequality is checked by an exact Taylor lower bound.

3. ** `r<11`.** From `C≥(1+r)(1+A)` and `C<K*(A+A²/4)`,
   
   ```
   1+r < K*(A+A²/4)/(1+A)
       < (91/20)(161/64)/(5/4) < 9.156875,
   ```
   
   using `1/4<A<7/4`. Thus `r<8.156875<11`.

### 5.2 Two scalar necessary inequalities

The activation and clearance estimates above imply

```
D(A,r) := (1+r)(exp(A)-1)-A-K*r < 0,
U(A,r) := (1+r)exp(A)-K*(A+A²/4) < 0.
```

The exact checker subdivides `[0,2]×[0,16]`, which contains the analytic domain. On each box it computes a rigorous exponential enclosure using degree-12 Taylor polynomials and the geometric tail

```
0 ≤ exp(a)-T₁₂(a) ≤ a¹³/13! / (1-a/14)       (0≤a≤2).
```

It rejects a box when the outward interval gives `D_lo≥0` or `U_lo≥0`. Boxes inside the stated dyadic candidate are retained; every outside box must be rejected.

Replay result:

```
SCALAR PASS visited 1975 rejected 837 retained 151 unresolved 0
```

This proves the displayed `A` and `r` box. The `x` box follows from `x=1/(1+r)`.

Finally, `C<K*G` gives

```
q > (1+r)/[K*(A+A²/4)] ≥ 47703245824/407648986119.
```

Since `q≤1-aᵢ` for each `i`, the stated uniform hazard upper bound follows. Also every tree denominator in the diagonal recursion satisfies

```
E = 1-x+x(Σ_{u<i}a_u+zz) ≥ 1-x ≥ 9/1033.
```

## 6. Existence, interiority, and degeneracy faces

* **Open-cube attainment is essential.** Reduction R starts from a failed milestone and invokes attainment to obtain a stationary global minimizer. It does not assume that an arbitrary witness or an arbitrary stationary point is global.
* **Zero-hazard faces.** Setting some `aᵢ=0` continuously deletes that positive hazard and reduces to a shorter diagonal tree, as in [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md) §4. The existing seven-cost diagonal theorem cited in [A1.md](A1.md) gives `K_D^(7)≥231/50=4.62>K*`; monotonicity covers still shorter trees. Thus an exact zero-hazard face cannot contain a sub-`K*` global minimizer. Stationarity in the deleted coordinate must not be imposed on that face.
* **Near-zero hazards.** The exact face argument does not provide a numerical `ε>0` such that every `aᵢ<ε` is excluded. Compactness gives a positive margin on the unknown minimizing set, but not an explicit one. This is part of the remaining computational obstruction in §7.
* ** `aᵢ→1`, `q→0`, and scale faces.** These are outside the open attaining domain. For fixed hazards, [TRUE-RADIAL.md](../../continuous/rate/TRUE-RADIAL.md) §4 proves divergence of the odds at both radial endpoints. The explicit candidate box additionally keeps every `aᵢ` below `0.88298` and keeps `x` away from both endpoints.
* **Ties and zero-weight edges.** The replay uses the smooth diagonal rational recursion on the open cube. It does not certify off-diagonal adverse-tie branches or assign a stationary equation to a degenerate face.

## 7. Interval pilots and the unresolved obstruction

### 7.1 Naive first-order shell gate

On the centered cube of radius `1/200`, the script starts with `2^8` boxes and uses outward first-order interval AD. A box is marked value-safe if `F_lo≥τ*`, or stationary-excluded if a gradient interval excludes zero. After 500 evaluations:

```
last-hazard exclusions: 235
value/scale/other exclusions: 0
unprocessed boxes: 286
excluded fraction of initial volume: 1.3358203432289883e-11
```

The run is inconclusive. Although the box count looks large, the excluded volume is tiny and shows the severity of interval dependency and depth-first subdivision.

### 7.2 Midpoint-gradient/Hessian comparison with DIAG_BRIDGE

A stronger mean-value gate uses a midpoint gradient and the interval Hessian on each box. The script compares it with `diag_bridge_pilot2.try_bound(..., "taylor2c")` on 36 boxes along the last-hazard and scale axes, with radii `1/1000`, `1/500`, and `1/200` and offsets `±1/100`, `±1/50`, and `±1/20`.

```
boxes:                 36
mean-value gate wins:  10
direct Taylor positive:20
cases where only the stationary gate succeeded: 0
```

All ten stationary-gate successes were already direct-Taylor positive; direct Taylor certified ten additional boxes. This is a finite pilot, not a universal comparison theorem.

**Critique of the early DIAG_BRIDGE route.** A stationary gate could help in a forced-majorant exterior where `H_{K*}` is negative but a complete domain cover shows that no global minimizing diagonal lies there. It would avoid proving the actual residual positive on every such box. In the early note/pilots examined here, however, I found no sampled box where it added coverage to the direct Taylor residual checker. It should therefore not be advertised as an annulus improvement without a larger certified cover.

### 7.3 Named unresolved obstruction

The remaining obstruction is a **finite rigorous cover of the explicit eight-dimensional candidate domain by value-safe or stationary-excluded boxes**. The naive gradient intervals require excessive subdivision, and there is no explicit positive lower margin for every individual hazard near the zero-hazard faces. A closure needs either:

1. quantitative near-face exclusion using the `4.62-K*` shorter-family gap; or
2. a stationary-aware interval/Newton cover with proved termination on the explicit domain in §1.

Until then, this note proves Reduction R and the scalar domain, not the milestone itself.

## 8. Replay

From this directory:

```sh
python3 -B -u diag_stationary_pilot.py identities
python3 -B -u diag_stationary_pilot.py scalar
python3 -B -u diag_stationary_pilot.py mean
python3 -B -u diag_stationary_pilot.py shell --radius 1/200 --max-evals 500
```

Or run everything and reproduce the saved log:

```sh
python3 -B -u diag_stationary_pilot.py all --max-evals 500 | tee diag_stationary_results.txt
```

The identity replay checks, at CENTER, the rational witness, and a nonstationary perturbation:

* `S_raw=1-B+KL=1` at each point's own odds;
* `E₇` equals an independent direct hazard dual variation;
* `E_r` equals independent forward radial differentiation minus `1/q`;
* at a small rational point, both exact conversions to `∂F/∂a₇` and `∂F/∂x`.

The complete replay took about 81 seconds in this environment, single process. The proof paths use exact `Fraction` or outward dyadic integer arithmetic; floats appear only in reported diagnostics.

## 9. Files

| File | Role |
|---|---|
| [DIAG_STATIONARY.md](DIAG_STATIONARY.md) | This reduction, scope analysis, obstruction, and replay |
| [diag_stationary_pilot.py](diag_stationary_pilot.py) | Exact identities, scalar certificate, and two interval pilots |
| [diag_stationary_results.txt](diag_stationary_results.txt) | Saved complete replay output |

## 9. Sharper scalar bounds using seven hazards

The exact [finite hazard gate](diag_stationary_finite_gate.py)
tightens the bounds of §5 for the same hypothetical minimizing
diagonal:

    A ∈ [647/2048, 959/1024],
    31/2000 < r < 2/5,
    a_i < 37/100  for every i.

Here is the analytic reduction behind the replay. Let P=1/q
and p_j=Σ_{i≤j} a_i. The root gain estimate in FAMILY-INTERIOR
§1 gives

    G ≤ Σ_j a_j (1+p_{j−1}/2)
      = A + (A²−Σ_j a_j²)/4.

AM–GM gives P≥(1−A/7)^−7 and Cauchy bounds Σ a_j²≥A²/7.
If one hazard is at least b and b≥A/7, the other six give

    P ≥ 1/[(1−b)(1−(A−b)/6)^6],
    Σ_j a_j² ≥ b²+(A−b)²/6.

For the first inequality use AM–GM on the other six factors
at the actual hazard u≥b. The resulting survival upper bound
(1−u)(1−(A−u)/6)^6 decreases for u≥A/7. The quadratic
u²+(A−u)²/6 increases on the same interval, giving the second
inequality. The gate at b=37/100 meets b≥A/7 throughout the
starting A range.

The first-level weights alone give
H≥Σ_j a_j/(r+p_{j−1})≥log(1+A/r)≥2A/(2r+A).
The integral lower bound uses decreasing 1/(r+t) and Jensen
on [0,A]. On an A-slab [a,u], use P_0 as the lower bound on P
at a and g_1 as the upper bound on G at u. For the hazard-floor
case also use A≥b. Both upper gain formulas are increasing in
A on the respective ranges.

Strict activation implies P<K*+1 and
r≥max(0,(P_0−1−u)/(K*+1−P_0)). Clearance gives r≤K*g_1/P_0−1.
Also C+δH=KG<K*g_1. Multiplying a lower bound for
C+δH−K*g_1 by 2r+a gives the convex quadratic

    [P_0(1+r)−K*g_1](2r+a)
        + 2a[(1+r)(P_0−1)−u].

The lower bound on H is applied to the actual positive δ
before decreasing δ to its slab lower bound. Thus even a
negative slab lower bound on δ preserves the inequality.
The quadratic must be negative at the hypothetical candidate.
Its minimum on the allowed r interval occurs at the vertex
clamped to that interval. Checking 1/4096-wide slabs across
[1/4,7/4] gives 2542 surviving slabs in the unrestricted
scalar check. Intersecting the radial interval with either
excluded range, or imposing the excluded hazard floor,
leaves zero slabs. All calculations are exact rational
bounds. This narrows the search for a minimizing diagonal.

## 10. Scalar restrictions using the tree flow

The [flow gate](diag_stationary_flow_gate.py) further restricts
a hypothetical minimizing diagonal below the milestone. Its
exact replay gives

    A ∈ [177/512,403/512],
    19/1000 < r ≤ 15/64,
    a_i < 3/10 for every i.

Write p_j=Σ_{i≤j} a_i and let H₀ be the combined weight of the
root's children. To bound G, use the prefix estimate for
n_{i−1}(0) from FAMILY-INTERIOR §1. There are at most six hazards
in a prefix that enters the root sum, so

    Σ_{j<i} a_j p_{j−1} ≤ (5/12) p_{i−1}²,
    G ≤ A + (5/12) Σ_i a_i p_{i−1}²/(r+p_{i−1})
      ≤ A + (5/12) ∫₀ᴬ p²/(r+p) dp.

The last inequality uses left rectangles for an increasing
function. A four-panel trapezoid sum over [0,A] bounds the
integral above since p²/(r+p) is convex. Evaluate the bound at the
upper A and lower r of a mesh box. Take its minimum with the
finite hazard bound in §9.

The normalized gain of a root edge is a_i and its denominator
is r+p_{i−1}. Consequently H₀ is a left rectangle sum for
1/(r+p). The gap between rectangle i and its integral is at least
a_i²/[2(r+A)²], by integrating

    1/(r+p_{i−1}) − 1/(r+p_{i−1}+t)
      = t/[(r+p_{i−1})(r+p_{i−1}+t)].

Use a four-panel midpoint lower sum for the integral, using
convexity, and add the lower bound on Σ a_i² from §9.

By the tree-weight identities in TRUE-RADIAL §2, all nonroot
edges contribute a total of G in normalized gain. Exactly A
comes from the edges out of the root. Every denominator is
at most r+A, hence H≥H₀+(G−A)/(r+A). The strict high-odds
inequality C+δH<K*G implies

    C + δ[H₀+(G_hi−A)/(r+A)] < K* G_hi,

where G_hi is any valid upper bound on G. To see the direction,
first put the bound with G−A into the strict inequality and
move its G term to the right. The resulting coefficient of G
on the right is K*−δ/(r+A)>0 by strict activation. Now use G_hi
and rearrange. In the mesh test G_hi≥A_hi, so using
(G_hi−A_hi)/(r_hi+A_hi) in the bracket gives a lower bound.
The lower δ is clipped at zero since the true δ is positive.

The script starts from the domain of §9 and uses closed mesh
boxes of width at most 1/512, intersected with the activation
and clearance restrictions. The integer count of surviving
boxes is 13256. Adding a hazard floor of 3/10 for any one
hazard leaves zero boxes. The test is symmetric in that chosen
hazard, using the same conditional AM–GM estimate as §9. The
retained boxes are a necessary domain, and a surviving box does
not assert existence of a stationary point.
