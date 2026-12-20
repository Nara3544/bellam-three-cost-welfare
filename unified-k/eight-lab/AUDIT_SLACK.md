# Independent audit of SLACK.md, slack_check.py, slack_polynomial.py

Auditor: independent challenge (mistral-5-0-flash).  Scope: re-derive cut2
and the actual-cutoff identity vs the prover, check signs and polynomial
clearance, and assess applicability for a global proof.  All tests are
exact (`Fraction` arithmetic, assertions enabled).  No git, no delegation.

Reproduction scripts (this directory):

    python3 -B audit_slack_independent.py   # re-derivation from scratch
    python3 -B audit_slack_degrees.py        # per-variable degree measurement
    python3 -B audit_slack_boundary.py       # boundary and domain probes
    python3 -B audit_slack_global.py         # tensor guard + face s=0 + corner a=0
    python3 -B audit_slack_search.py         # random counterexample search

## 1. What was independently re-derived and confirmed

Every mathematical identity in SLACK.md was re-derived from scratch in
`audit_slack_independent.py` (no code shared with `slack_check.py` or
`slack_polynomial.py` except the `CENTER` constant).  All checks pass at
the rounded CENTER, at K in {0, 227/50, 204903/45097, 454361/100000, 8},
and at five off-center rational profiles including two adversarial ones
(`a_1=1/1000, x=99/100` and `a_7=95/100, x=1/2`).

| # | claim in SLACK.md | verdict |
|---|---|---|
| (a) | `t_j(v) in [c_{j-1}, c_j]` and `>= s` for all `v in [c_j,1]` | confirmed (analytic proof + 101 samples per j) |
| (b) | `c_j - u = P_{j-1} b_j(v)` and `e(u) = Z_j - b_j(v)` | confirmed exactly |
| — | `e(U_i)=D_i`, `e(c_j)=Z_j` on the diagonal | confirmed exactly |
| (1) | `h(c_j)-h(u) = L_{j-1} b_j / (e(u) Z_j)` | confirmed exactly |
| (2) | `h(c_j)-h(u) >= L_{j-1} b_j / Z_j^2` (concavity) | confirmed; `h'' = -2L_{j-1}/(P_{j-1}^2 e^3) < 0` verified |
| (3) | `h(v)-n(v) = sum_j b_j(h(c_j)-n(u_j))/e(v)` | confirmed at all 64 nonroot nodes |
| — | `n <= h` inductively | confirmed at all reachable nodes, all tested K |
| (4) | `der1` closed form = depth-1 derivative recursion | confirmed exactly |
| (5) | `cut1` closed form = depth-1 exact recursion | confirmed exactly |
| (6) | `cut2` closed form = depth-2, exact-depth-1 recursion | confirmed exactly |
| — | `der1 <= cut1 <= cut2 <= actual slack` | confirmed at all test points |
| (7) | `P_K = H_K*Pi_Z2 + S_pol = Pi_D*Pi_Z2*t*(1-F+der1)` | confirmed exactly at 3 K values + 5 probes |
| — | `Lambda_j = t*q*L_j` recurrence | confirmed exactly |
| — | `1-F`, `1-F+der1`, `1-F+cut1`, `1-F+cut2` affine in K | confirmed (second difference = 0) |
| — | `D_i, Z_j, d, q > 0` on the open cube | confirmed at all test points; see Objection 3 for the corner |

The existing checkers `forced_limit.py`, `slack_check.py`,
`slack_polynomial.py` all pass when run.  The prover's internal
assertions (edge identities at every tree node, `n<=h`, truncated slack
`<=` actual slack, tree ratio matching `a2_hessian.ratio`) are consistent
with the independent re-derivation.

**No mathematical error was found in the pointwise claims.**  The
identities, signs, concavity direction, closed forms, and polynomial
clearance are all correct as stated.

## 2. Concrete objections

### Objection 1 (blocking for the global route): P_K degree explosion

SLACK.md §4 proposes `P_K = H_K*Pi_Z2 + S_pol` as the cleared polynomial
for a whole-cube certificate, and §6 calls this "the immediate
reproducible next step."  Measured per-variable degrees
(`audit_slack_degrees.py`, exact finite differences):

| polynomial | degrees (a_1..a_7, s) | tensor entries | int64 GB |
|---|---|---:|---:|
| `H_K` (A1 forced) | (9,8,7,6,5,4,3,8) | 5,443,200 | 0.04 |
| `P_K` (improved) | (23,20,17,14,11,8,5,22) | 2,028,136,320 | 16.2 |

This is a **373x tensor increase**.  More decisively, A1's own
`exact_tensor` guard

```python
if prod(max(comb(n, i) for i in range(n+1)) for n in deg) >= 2**61:
    raise OverflowError('factors')
```

evaluates to `4.8e30` for P_K's degrees versus the `2^61 = 2.3e18`
limit — an excess of **12 orders of magnitude**.  `exact_tensor` would
raise `OverflowError('factors')` immediately.  The Bernstein-subdivision
route that certified A1's `H_K` **cannot certify `P_K`** without a
fundamentally different method (factored-form SOS, DAG-based interval
arithmetic, or a different clearing that avoids the `Pi_Z2` factor).
SLACK.md §6 does not acknowledge this quantitative obstruction; it says
only "apply an exact whole-domain certificate to `P_K`."

### Objection 2 (blocking for the global route): face s=0

On the face `s=0` (i.e. `x=1`), `D_1 = s = 0`, so `Pi_D = 0` and
`P_K = 0` identically.  The implication

```
P_K >= 0  =>  1-F+der1 = P_K/(Pi_D*Pi_Z2*t) >= 0
```

requires `Pi_D*Pi_Z2*t > 0`, which **fails on this face**.  Probes
(`audit_slack_global.py`) show `1-F+der1 ~ 2.6e3` at `s=1e-5` (it blows
up like `1/s` because `h(U_1) = K - d/s -> -inf`), while `P_K ~ 3.6e-9`
(tends to 0).  The inequality `1-F+der1 >= 0` does hold in the limit, but:

* `1-F+der1` is **not continuous** at `s=0` (it diverges), so a standard
  continuity argument does not apply directly;
* the correct chain is `1-S_raw >= 1-F+der1` on the open cube, then
  `1-S_raw >= 0` on the closed cube by continuity of `1-S_raw = B-KL`
  (which *is* continuous).  This chain is valid but is **not written out**
  in SLACK.md; §4 says only "on the open cube all cleared denominators
  are positive" and §6 says "including an explicit boundary argument"
  without providing one.

A whole-cube Bernstein certificate for `P_K` would see `P_K = 0` on the
entire face `s=0` and must separately justify why this implies nothing
bad about `1-F+der1` there.

### Objection 3: corner a=0 has d=0, violating the prover's own assert

At `a = (0,...,0)`, `q=1`, `M = 1-q(1+0) = 0`, `d = 0`.  `Profile.__init__`
in `slack_check.py` asserts `self.d > 0`, so the pointwise checker
**cannot evaluate at this corner**.  Mathematically `1-F+der1 = 1 > 0`
there (`F=0`, `der1=0` since every term carries a `W_i` factor), but
`L_0 = d = 0` means the derivative lower bound `L_{j-1}*b/Z^2`
degenerates to 0 — the bound is still valid (0 <= actual drop) but the
strict-positivity chain `L_j > 0` that SLACK.md §1 relies on ("Every
`L_j` is positive on the open diagonal") breaks at this corner.  A
global certificate must handle `a=0` as a separate boundary case.

### Objection 4: cut2 second-generation denominators are rational, not polynomial

SLACK.md §4 says cut1/cut2 "additional actual-node denominators would
also have to be cleared."  This audit quantifies the burden
(`audit_slack_search.py`): the second-generation coefficient
`b_l(u_ij) = (f_l/q)(u_ij - c_l)` with `u_ij = t_j(U_i)` expands to

```
b_l(u_ij) = (a_l/P_l) * x * [(P_l - P_j) - (a_j/(1-a_j))*(P_j - P_{i-1})]
```

which carries denominators `P_l * (1-a_j)`.  Clearing cut2 globally
requires multiplying by `prod_l P_l^2 * prod_j (1-a_j)^2` **on top of**
`Pi_D * Pi_Z2`, pushing degrees well beyond P_K's already-infeasible
(23,20,17,14,11,8,5,22).  The cut2 global route is strictly harder than
the der1 route and should not be described as a near-term "next step."

### Objection 5 (minor, notation): equation (3) sum range

SLACK.md §2 equation (3) writes `sum_j b_j(v)[h(c_j)-n(u_j)]/e(v)` and
the recursions for `n(v)`, `h(v)` write `sum_{c_j<v}`.  Neither excludes
`j=0` (the zero-cost seller, `c_0=0`).  The code correctly iterates
`range(1, m+1)`.  DIAGONAL-LOWER.md uses the correct `sum_{0<c_j<v}`.
Including `j=0` would require `h(0)` and `n(t_0(v)) = n(0)`, both
outside the domain `v >= s`.  The note should match DIAGONAL-LOWER.md's
notation.

### Objection 6 (minor, robustness): `affine_root` assumes root in (0,8)

`slack_check.py:affine_root` asserts `v0 > 0 > v1` where `v0 = value(0)`
and `v1 = value(8)`.  This is an unstated assumption that the unique
root lies in `(0,8)`.  It holds for all tested profiles but would fail
silently-as-assertion-error for a profile whose root lies outside.

### Objection 7 (minor, robustness): tree size assert is profile-dependent

`slack_check.py:tree_stats` asserts `len(nodes) == 65`.  This holds for
all generic profiles (the branching structure is determined by the
ordering `c_1 < ... < c_m` and `U_i = c_{i-1}`, which is fixed on the
diagonal).  But for non-generic profiles where a cutoff coincides with an
existing node value (e.g. `t_j(v) = c_l` for some `l`), the tree would
have fewer distinct nodes and the assert would fail.  The mathematics
remains valid; the checker is fragile.

### Objection 8 (precision): cut2 margin at K=4.54361 is only +6.15e-8

The cut2 margin at `K=454361/100000` is `+6.146e-8` at the rounded
center and `+3.278e-8` at full-precision CENTER.  Perturbation probes
(`audit_slack_boundary.py`) show the margin *grows* away from center
(worst `+5.5e-6` at distance 0.001, `+5.5e-4` at 0.01, `+5.7e-2` at
0.1), confirming center is near a local minimum of the margin.  But any
whole-cube certificate must resolve a sign at magnitude `1e-8`, requiring
extremely deep subdivision near the center — compounding Objection 1's
tensor-size problem.

## 3. Global-proof applicability assessment

**Pointwise claims: sound.**  Every exact rational assertion in
SLACK.md, `slack_check.py`, and `slack_polynomial.py` was independently
reproduced.  The pointwise removal of the `K=4.54` obstruction is
correct.

**Global route via P_K (der1): blocked in practice.**  The degree
increase (Objection 1) puts P_K far outside the reach of the existing
Bernstein infrastructure.  A different certificate method is required,
plus explicit boundary arguments for the face `s=0` (Objection 2) and
the corner `a=0` (Objection 3).

**Global route via cut2: strictly harder.**  Additional rational
denominators (Objection 4) make clearance more expensive than der1, not
less.

**Plausibility of the global claim.**  Random search found no
counterexamples: over 500 uniform random cube points at `K=4.54`,
minimum `1-F+der1 = 1.003`; over 200 points within +/-0.05 of CENTER at
`K=4.54361`, minimum cut2 margin `= 1.2e-2`.  The global inequality is
plausible but unproven, and the margin landscape suggests the binding
constraint is localized near the A2 center — which is exactly where A2's
local Hessian certificate already operates.  A localization strategy
(certify globally outside a box, use A2 inside) may be more feasible
than a whole-cube polynomial certificate, but SLACK.md does not propose
this.

**Raw monotonicity / clipped-score identification.**  SLACK.md §6.4
correctly states this remains open.  This audit confirms the algebraic
identities are unconditional but offers no new evidence on the clipped
canonical score question.

## 4. Summary verdict

| area | verdict |
|---|---|
| cutoff identity `t_j(v)` and edge identities | correct |
| h-drop (1), derivative bound (2), concavity sign | correct |
| raw/forced difference (3), induction `n<=h` | correct |
| der1/cut1/cut2 closed forms vs recursion | correct |
| polynomial clearance (Lambda, S_pol, P_K identity) | correct |
| affineness in K for root extraction | correct |
| denominator positivity on open cube | correct |
| **P_K as a global certificate vehicle** | **blocked: 373x tensor, trips A1's own OverflowError guard by 12 orders of magnitude** |
| **face s=0 boundary argument** | **missing; P_K=0 there, implication chain not written out** |
| **corner a=0 (d=0)** | **unhandled; prover's own assert excludes it** |
| cut2 global clearance | strictly harder than der1; rational denominators quantified |
| equation (3) sum-range notation | minor: should exclude j=0 explicitly |
| `affine_root` (0,8) assumption | minor: unstated |
| tree-size assert 65 | minor: profile-dependent |
