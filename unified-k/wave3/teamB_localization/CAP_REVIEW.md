# CAP_REVIEW.md — independent audit of the prefix cap

## Scope and verdict

Reviewed the current versions of [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md), especially its final section at line 95, and [verify_prefix_cap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_prefix_cap.py).

- `TAIL_MOTION.md` SHA-256: `d5a0f5490195121f1d39ef0b29c874099213aa4a366fc20852b1f1b3402cae`
- `verify_prefix_cap.py` SHA-256: `487dc4612daa24fe5b03fd789fe8f2fbd925e0d2928df512aeb6a7b3ad171455`

**Verdict: no mathematical objection found.** The last-split reduction, the new `t < 3/10` argument, the `H` lower bound, the `F`/`G` algebra, and the outward rational interval tests are sound under the attaining-seller, high-normalization, activation, and frozen-certificate hypotheses imported by `TAIL_MOTION.md`.

I reproduced:

```text
python3 -B verify_prefix_cap.py  -> PASS 3363
python3 -B verify_tail.py        -> PASS 2645
```

## Objections

**Blocking objections: none.**

Two non-blocking documentation objections remain:

1. The endpoint interval `[3/10, Z_upper−1/10]` uses the preceding subsection's strict conclusion `B > 1/10`, but the final section does not explicitly say so. It should state that `t = Z−B < Z−1/10`. The inference itself is correct.
2. “Full activation” is not defined locally in `TAIL_MOTION.md`. The scalar proof uses the consequences `Y_i < 1`, `1/q ≥ exp(Z)`, and `0 < h < s`; in the cited framework these follow already from rank-one activation `n(θ_1(1)) > 0`. The intended activation hypothesis should be named explicitly so that the scope is unambiguous.

## Independent checks of the hypotheses

### 1. Last-drop reduction

At a strict split, `t` is the sum of `z_i` over the prefix and `B` the sum over the suffix. Moving to a later strict split therefore increases `t` and decreases `B`. Consequently the last strict split has the largest `t` and smallest `B`; proving `t < 3/10` there proves it at every earlier strict split as well.

At that last split, all later suffix maxima equal `x`, so `x = Y_m`. Every successive root-record height is at least `x`: earlier records exceed `x` by the strict split, and later records have height `x`. This is exactly the qualification needed for the logarithmic `H` bound. Randomized diagnostic checks of these order and record claims passed in 4,182 cases; the proof itself is the prefix/suffix argument above.

### 2. Cutoff and high-equality hypotheses

The strict split gives

```text
c_{j−1} < U < c_j,     U = 1−Qx.
```

Earlier high cutoffs are at most `c_i ≤ c_{j−1} < U`, hence their scores are at most `n_0 = n(U)`. Bidding `U`, with acceptance `F_{j−1}`, weakly beats every tail bid at value 1 and hence at every lower tracked value; adverse ties preserve the conclusion. Thus tail cutoffs are at least `U`, and `n̄ ≥ n_0`.

Writing `e = n̄−n_0 ≥ 0`, the high equality therefore gives

```text
1/q ≤ t n_0 + B n̄ = Z n̄ − t e,
```

and in particular `n̄ ≥ 1/(qZ) = (1+Z+d)/Z`. These are the precise consequences used in the new section.

### 3. Activation and scalar range hypotheses

Since `M > 0`, `h = d/K > 0`. On the first segment, `n(u) = (K−d/u)_+`; rank-one activation and `θ_1(1) ≤ 1−Y_max ≤ 1−x = s` imply `d/K < s`, hence `0 < h < s`.

Activation also gives `Y_i < 1`. Since `z_i = a_iY_i < a_i` and `q = Π(1−a_i)`,

```text
1/q ≥ exp(Σ a_i) ≥ exp(Z).
```

Together with the canonical upper score `K+1`, this supplies `Z < 4` and the other range bounds used in the first subsection. The actual `K` is at most `κ = 91/20`; replacing positive `1/K` coefficients by `1/κ` below is therefore in the safe direction.

### 4. The `H` hypothesis

I independently reconstructed the bound rather than only checking its numerical use. For a first-level child, the selected argument `u_i` is at most its high cutoff, so `E(u_i) ≤ E(cutoff)`. Its certificate weight is consequently at least

```text
z_i / (s + preceding z-mass),
```

because every root-record height is at least `x = 1−s`. Summing these weights over the successive record blocks gives the left rectangle sum for the decreasing function `1/(s+t)`. That sum is at least

```text
∫_0^Z dt/(s+t) = log(1+Z/s).
```

All other nonroot weights are nonnegative, so `H ≥ log(1+Z/s)`. The direction is correct: for a decreasing integrand, the left rectangle sum overestimates the integral, and `H` is bounded below by that sum.

In the verifier, `log_lower(z,S)` is a lower bound on this quantity throughout a box: the logarithm is minimized at lower `Z` and upper `s`, and the positive atanh series through degree 63 is a lower bound. I also checked 10,000 independent rectangle sums and 1,620 series/box-corner cases without a violation.

### 5. Frozen motion, flow, and local source

The affine map `φ(p) = 1−(1+ε)(1−p)` preserves acceptance on the conjugated tail bidding problem and scales profits by `1+ε`. Strict gaps and all finitely many fixed-child gaps survive for sufficiently small positive `ε`, including a cutoff equal to `U` and zero-gap edges.

The flow inequality (2) is valid. A tracked child cannot come from a prefix rank, because such a child has value at most `c_i ≤ c_{j−1} < U`. Hence tracked edges are tail edges. Cancelling incoming and outgoing tracked flows leaves only root tail input and nonnegative untracked-child terms, giving

```text
Σ_tracked w [1+t−(1−v)/Q] ≤ B.
```

The bracket is increasing in `v` and equals `D` at `v = U`, so `D W ≤ B` as claimed.

At a tracked node, the normalized canonical recursion gives

```text
(K−n(v))E(v)/q + Σ g_i n_i = d.
```

Substitution yields exactly the displayed local source

```text
d−(K−n(v))(1+t)−Σ_prefix z_i n_i.
```

Using `n_i ≤ n(v)`, `Σ_prefix z_i = t`, and `n(v) ≥ n_0` gives the penultimate lower bound `d−K(1+t)+n_0`. Testing the canonical recursion at `U` gives `(K−n_0)D ≤ d`, hence `n_0 ≥ K−d/D`. The derivation of inequality (1) and of the new retained-source inequality has the correct sign: the source lower bound must be negative, after which `W ≤ B/D` can be applied without reversing the inequality.

## New `F`/`G` reduction

The retained source inequality is

```text
I = D(H+n̄)+d−K(1+t)+n_0 ≤ 0,     D = s+t.
```

Using `n̄ ≥ n_0 ≥ K−d/D` twice and simplifying gives

```text
D H/K + s − h/D ≤ 0.
```

Since `K ≤ κ` and `h < s`, this implies the stated weaker condition

```text
F = D H/κ + s − s/D ≤ 0.
```

Alternatively, using `n̄ ≥ (1+Z+d)/Z` once and `n_0 ≥ K−d/D` once gives

```text
D H/K + D(1+1/Z)/K − t + h(D/Z+1−1/D) ≤ 0,
```

which implies the stated `G ≤ 0` after replacing the two positive `1/K` coefficients by `1/κ`.

For fixed `Z,s,H,h`, `F` is nondecreasing in `t`, while

```text
G''(t) = −2h/D^3 < 0.
```

Thus `F` can be tested at `t = 3/10`, and a concave `G` is positive throughout the interval if it is positive at both endpoints. If `t ≥ 3/10`, the previous subsection's `B > 1/10` places the actual `t` inside `[3/10,Z_upper−1/10]`.

## `verify_prefix_cap.py` soundness

- The initial box covers `0 ≤ Z ≤ 4` and `0 ≤ s ≤ 1`.
- `Z_upper ≤ 3/10+1/10` is a valid rejection: `t ≥ 3/10` and `B > 1/10` would force `Z > 4/10`.
- `low = (exp_lower(z)−1−z)/κ` is a lower bound on `h`: the degree-ten Taylor sum is below `exp(z)`, and `exp(Z)−1−Z` is nondecreasing. After the activation guard, `low ≤ h < s ≤ S`.
- The `F` test uses lower `D,H,s` and upper `S` in the negative term, so it is a genuine outward lower bound.
- At either `G` endpoint, the coded coefficient `c = L/Z_upper+1−1/L` is below the actual coefficient. Since `h ∈ [low,S]`, `min(low*c,S*c)` is a valid lower bound for the `h` term, regardless of the sign of `c`. The other terms also use outward lower bounds.
- Both endpoint tests must be strictly positive before a box is rejected. Every other box is subdivided, and excessive subdivision raises `ValueError`; no unresolved box is accepted.
- The executed run has positive denominators throughout and terminates with exactly `PASS 3363`.

As diagnostics, not as a substitute for the proof, 7,402 random feasible box points and 14,804 endpoint comparisons all respected the coded lower-bound directions. Independent arbitrary-parameter checks of the `F`/`G` implications also passed.

## Reservations

This audit does not reprove the external attainment theorem, finite-support canonical recursion, the `K ≤ 91/20` witness, or the existence of the frozen maximizing certificate. It checks their use in this argument, including the tree flow and `H` bound. Subject to those explicitly imported hypotheses and the two documentation clarifications above, the new prefix-cap section and its verifier are valid.
