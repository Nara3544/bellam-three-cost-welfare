# Active first leaves and the first high cutoff block

In the attaining setting of SPLIT_JOINT let r be the smallest
positive rank maximizing high profit among positive ranks.
Write s₀=1−Y_r, t₀=Σ_{1≤i≤r} z_i, c=c₁, C=1/q and h=d/K.
Under full activation, h<s₀<c. We prove an activation margin
even without a strict split. When a last strict split exists,
the entire initial high cutoff block has t₀<1/10, whether or
not the first rank is bypassed. The larger prefix gain t may
include other blocks.

## Stationarity with the root retained

Apply the two-sided fixed-R motion of INACTIVE_BYPASS, now
including the root among parents of first leaves. For each
parent v>c let T_v be its first cutoff and G_v the total
gain divided by q from ranks one through the smallest
positive winning bid at reserve c. Put ℓ_v=(v−c)/(1−c).
With the root of weight one, the identity is

    c C(1+H)/[K(1−c)] =
        Σ_{v>c} w ℓ_v [1−h/T_v−h G_v/T_v²].                 (1)

Indeed at every such parent T_v≥s₀ by monotone acceptance,
and T_v<c. The first group has common maximizing argument
T_v since the score is strictly increasing from h to c.
Every other positive child is at least c. Keep F₁ and
higher cumulatives fixed, vary u=f₁/F₁ with R=c/X fixed,
X=(1−c)/(1−u), and move prices and values ≥c affinely
fixing one. All positive bid comparisons at c are preserved,
including ties. Map every first group to its new common
cutoff. These choices are feasible on both sides, since
all comparisons from reserves ≥c are conjugated by the map
and the first cutoffs stay strictly above activation.

In units qX, the gain G_v/X has derivative ℓ_v and
T_v/X has derivative −ℓ_v by the reserve-profit equality
in INACTIVE_BYPASS. The denominators and incoming weights
of parents ≥c stay fixed. Both M/(qX) and 1/(qX) have
derivative R/[F₁(1−u)²]=c C/(1−c), where M is mean cost.
Differentiate the frozen high sum minus 1/(qX) at its
two-sided maximum. Each first group contributes the derivative
of (G_v/X)(K−d/T_v). The mean derivative is charged at every
nonroot, first leaves included, and the root charges the
derivative of 1/(qX). Divide by K to get (1).

## Bounds

We have Z<1. Otherwise C≥exp(Z/(1−h)) and C=1+Z+Kh
imply exp(1/(1−h))≤2+4.55h by monotonicity in Z. Yet

    exp(1/(1−h)) ≥ (8/3)(1+h+3h²/2)>2+4.55h

by the negative discriminant of the difference. Write
e=Σ_{1>v>c} wℓ_v. The subtree flow identity in SPLIT_CAP
gives Σ_nonroot wv=Z. The root's first leaves contribute
exactly t₀ to that sum. Using ℓ_v≤v and also
(v−c)₊/(1−c)≤(v−h)/(1−h) on the low support gives

    e ≤ min(Z−t₀, (Z−hH)/(1−h)) < 1.

At the root T₁=s₀ and G₁=t₀, and t₀≥c_r−s₀≥c−s₀
by replacing every cost through r with c_r in the gain sum.
Other brackets in (1) are at most 1−h/c. Consequently

    c C(1+H)/[K(1−c)] + h t₀/s₀² [1−e s₀/(s₀+t₀)]
        ≤ (1+e)(1−h/s₀).                                   (2)

In particular s₀−h > h²/[K(1−h)] since C>1+Z>1+e.
This margin uses no restriction on the number of positive
profit records.

## Last split

Suppose t₀≥T=1/10. At a last strict split s₀<s and
T≤t₀≤t<17/100 by SPLIT_JOINT. Use its three odds regimes
and denote box endpoints by z,Z_high and s_low,S.
The direct prefix weight is at least

    T/s + log((s+t)/(s+T)).

Indeed the first block weighs t₀/s₀≥t₀/s and subsequent
left rectangles dominate the remaining integral. Replacing
t₀ by T only weakens the bound. Thus DP+B in SPLIT_JOINT
(2) is at least (S+T)T/S+z−T, since the expression with
the log is increasing in t, and at t=T the expression
decreases in s. Use the same weight bound through Z for H
and take the maximum with the whole-list log and its finite
correction. The deficit I is at least T h (1/s−1/D)
by the exact first block score K(1−h/s₀).

In verify_split_leaf.py let l denote the current lower h,
H_min the weight lower bound and E the upper e computed
before the four updates. It remains an upper bound throughout.
Set v=[(1+z)/κ+l]/(1−l). By (2),

    l v(1+H_min)+l T/S² [1−E S/(S+T)] ≤ (1+E)(1−l/S).

Multiplying (2) instead by s₀ gives the lower s₀ used by
the code, using s₀≥l on the first term, s₀≤S on the second.
Use this lower s₀ instead of l in the hazard product test
since every Y_i≤1−s₀. The remaining tests are SPLIT_JOINT
(3) with P=T/S, first without and then with the deficit.
Run python3 -B verify_split_joint.py for the upstream odds
and cap, then python3 -B verify_split_leaf.py. The latter
prints PASS 287, PASS 247 and PASS 301. The numerical tests
check scalar inequalities, not the derivation of (1).

## Resolution of the six review points

1. Put δ=d/X, z_v=T_v/X and g_v=G_v/X. Then
   δ/(K z_v)=h/T_v and δ g_v/(K z_v²)=h G_v/T_v².
   Differentiating g_v(K−δ/z_v) gives precisely the bracket
   in (1) times Kℓ_v, plus −δ' g_v/z_v for the leaf weights.
2. By definition t₀=Σ_{i=1}^r f_i(1−c_i)/q. This is at least
   (F_r−q)(1−c_r)/q=Y_r−(1−c_r)=c_r−s₀.
3. Bypassing rank one means r>1. Inactivity means s₀≤h.
   They are distinct. Here s₀>h and the high parent retains
   every edge through r at s₀, including when r>1. Its
   contribution is always 1−h/s₀−ht₀/s₀².
4. For the true quantities H≥Z follows from Σwv=Z and v≤1.
   First decrease h to l at fixed true H,Z, which increases
   (Z−hH)/(1−h). Only then enlarge Z and decrease H.
   This proves the bound even if the box endpoints reverse
   the order of Z and H. No sampled behavior is needed.
5. In the code s is the *lower box endpoint* and S the upper.
   A lower h bound above the lower endpoint does not exclude
   all points in the box. Only the upper endpoint test is used.
6. Y_i≤Y_r for all positive i is the defining maximum in
   the first paragraph. The choice of the smallest maximizer
   gives strict inequality for earlier positive ranks.
