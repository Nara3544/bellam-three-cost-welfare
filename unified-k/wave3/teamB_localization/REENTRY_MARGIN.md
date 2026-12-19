# Relative exclusion at the first high cutoff

Use INACTIVE_REENTRY, with Q₁=q/F₁, Q=q/F_l and C=1/F_l.
For every attaining seller with inactive first high branch,

    F_l(1−c_l) − q(1−h) > (3/20) f₁(1−c₁).                    (1)

This holds with arbitrary bypasses. It bounds the signed cutoff
gap, even when the physical cutoff is clipped at zero.

## Removing the active-leaf denominators

Let M₁=Σ_J wℓ, T=A(1+H), R₀=δ/K, c=c₁, and denote the
braces of INACTIVE_REENTRY (1) by B(e) (its Q is Q₁ here).
For each active group Z>R₀ and 0<ℓ≤1, hence
(R₀+e)ℓ/(Z+eℓ)≤1. From INACTIVE_BYPASS (2),

    Σ_J w(1+g/Z)δℓ/Z = K M₁−T.

The disjoint parent and leaf groups have total weight at most H.
Consequently

    (R₀+e)B(e) ≤ (R₀+e)T/(Q₁+e)+K M₁−T+A Q₁ H/(Q₁+e)
                = K M₁+A[R₀(1+H)−Q₁]/(Q₁+e)
                ≤ K M₁ max(1,R₀(1+H)/Q₁).

The last line uses A≤T≤K M₁ if the correction is positive.

Write X=hH/(1−c), Y=h/(1−c), so R₀(1+H)/Q₁=X+Y.
Every nonroot value exceeds h, and ℓ=(v−c)/(1−c) on J.
Thus by LIVE_BLOCK's edge cancellation and INACTIVE_MASS,

    M₁+X ≤ z/[Q(1−c)] ≤ log(C)/Q < 3 log(C)/C ≤ 3/exp(1).
    Y < c_l/(1−c_l) ≤ (111/20)/exp(1)−1.

Here h<c≤c_l. If X+Y≤1 use the first bound directly.
Otherwise M₁(X+Y)≤(M₁+X+Y)²/4. Both give

    (R₀+e)B(e) < (6/5) K.                                   (2)

## One finite motion

At the high root write m=δ/K−Z>0 as in INACTIVE_REENTRY.
If m≤3u/20, choose e=6u/23. The root denominator is
R₀+e−m>0 and at most R₀+e. The root gain g is at least u.
Keeping just this root and dropping the positive D in the
numerator of INACTIVE_REENTRY (1) would require

    (u−e)(e−3u/20) < (6/5)e².

But the left side divided by e² equals 289/240>6/5.
Thus m>3u/20. Multiplication by qx gives (1), since
qx=F₁(1−c₁) and u=f₁/F₁. In particular when l=1 this
forces c₁−h < (17/20)(1−Q₁)(1−c₁)/Q₁.

Run python3 -B verify_reentry_margin.py for the constant
comparisons and the exact algebraic cancellation. This proof
uses the stationary certificate, not sampled optimal sellers.
