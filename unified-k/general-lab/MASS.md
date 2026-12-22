# Eliminating the last inactive price from the collapse test

Work at attained odds with the notation and hypotheses of
[fixed-live collapse §3](../../continuous/general-inactive-collapse/FIXED_LIVE_COLLAPSE.md).
Let m be the live count, K ≤ T < S with S a proved unrestricted
odds lower bound after collapse. Set a equal to the sum of live hazards,
C0=(1−a/m)^(-m), D=C0−1−a. By AM–GM on live survivals and
[LIVE_BLOCK](../wave3/teamB_localization/LIVE_BLOCK.md),
C ≥ C0, z ≤ (1−b)a and d ≥ D+ab. In particular D>0.
Put p=1 for one inactive rank and p=Q otherwise.

At a selected argument u attaining n(b)>0, the
[prefix score inequality](../../continuous/general-inactive-collapse/PREFIX_SCORE_LEAKAGE.md)
gives Q u n(b) ≤ K L(u)−d ≤ Ku−d. For a single inactive
rank L(u)=Qu, hence n(b) ≤ K−d/(Qu). Thus in both cases
p n(b) ≤ T−a−D/b, forcing T>a and T−a>D. Multiplication by
1−b and AM–GM on (T−a)b+D/b give

    p n(b) z/C ≤ a/C0 (sqrt(T−a)−sqrt(D))² = H(a).

The strict positive dW term of the collapse floor gives

    η/p > (1−T/S) / sup H.

For multiple inactive ranks this means η > g/(g+sup H), g=1−T/S.
This step uses no ordering of the live ranks. It is conditional on the
shorter unrestricted bound, so a diagonal lower alone cannot start induction.

At nine costs take T=4.48146 and S=4.5436 or 4.625 from the
eight- and seven-cost results cited by fixed-live collapse §6.
The consequences are η>1/56 for one inactive rank and η>1/26 for two.
These exclude small conditional masses only.

Run python3 -B verify_mass.py without optimization. C0<T+1 implies
a<2 in both cases. On each closed interval of width .001 use its right
endpoint for the numerator a, left for C0 and both radicands because
D increases and T−a decreases. Clip the difference at zero before
squaring. Integer square roots bracket each radical within 10^(-10).
The assertion tests the negation η≤1/n using 1/p≤n/(n−1) for two ranks.

## Retaining both weight terms after the initial audit

Every live root edge of normalized gain g contributes weight g/L(v)
at its selected child, with L(v) ≤ C since v ≤ 1. These gains sum
to z. Thus W ≥ z/C ≥ 1/(K+1) by high equality and the score ceiling.
Also D < T−a above implies C0 < T+1 directly.

Let y=D/C0. Since d ≥ C−1−a, we have d/C ≥ y. Using
K Q c₁ > d and the weight bounds gives

    (z−Q c₁ W)/z ≤ 1−y/T,
    (C+dW)/C ≥ 1+y/(T+1).

Consequently the same collapse argument replaces H by
H(a)(1−y/T)/(1+y/(T+1)). This uses the two sides of the same
fraction in §3 of fixed-live collapse. As y=1−(1+a)(1−a/m)^m
is increasing (derivative a(1+1/m)(1−a/m)^(m−1)), the left endpoint
gives an upper multiplier. The last two replay calls give η>1/54
and η>1/25 respectively. These strengthened calls postdate AUDIT_MASS.

## Root Jensen refinement

See [the derivation in §4](AUDIT_WEIGHT_CREDIT.md) and run
`python3 -B verify_mass_jensen.py`. The script uses rational heap keys.
The audit's bounds are η>1/53 and η>1/24.

For a second, uniform-grid check, convexity gives
L(v_i) ≤ v_i L(1) ≤ c_i(C−d) at a live root child. Hence both
Jensen lower bounds on W and W/X in that derivation gain a common
factor 1/(1−d/C). Also d ≥ C−1−a+ab and b>d/T imply
d/C ≥ y/(1−a/T) = Y, increasing in a. So replace y in the
credit multiplier only by Y/(1−Y), excluding Y≥1 since L(1)>0.
Use the left endpoint for Y. This proves the same integer floors
with 4000 uniform cells each, using even the rounded seven-cost
odds lower 4.625. This refinement postdates the audit.
