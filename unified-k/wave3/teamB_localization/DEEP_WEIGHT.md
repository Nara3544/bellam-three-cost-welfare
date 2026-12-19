# Required gain below the first level

Use the notation of THREE_LIVE with any number of live ranks.
Write W₀ for the weight of the first-level nodes. For D=1−μ+z,

    W ≥ W₀ + [C+dW−N₀(1−Q)(z−QcW)−Kz]₊/(KD).

Indeed G is the sum of w L_v at all nodes entered through live
edges. The first level contributes exactly z and all deeper
terms have L_v≤E(1)/F=D. Thus G≤z+D(W−W₀), and substitution
in THREE_LIVE (1) proves the claim. In particular both lower
bounds on W in GEOMETRIC_WEIGHT's checker are first-level
bounds and can be used as W₀. They are held fixed during
refinement to avoid counting the deeper nodes twice.

## An alternative shifted product estimate

Put B=b−μ, A=1−b, Δ=Aa−z as in GEOMETRIC_WEIGHT.
For any M≥B set s=(M−B)²/(2M−B). Then

    W₀ ≥ n[(1+z/(B+s))^(1/n)−1] − AΔ/M².

In fact for x≥B and δ≥0, the minimum of 1/(x+δ)+δ/M²
is 1/x for x≥M and (2M−x)/M² otherwise. On [B,M]
the latter is at least 1/(x+s) by concavity of
(2M−x)(x+s) and evaluation at both endpoints. Apply this
at x=B+p_i and δ=A−y_i and telescope as in GEOMETRIC_WEIGHT.
This alternative bound is independent of the deeper-node test.

## Four live ranks

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_deep.cpp
-o /tmp/bdeep and then /tmp/bdeep. PASS 46188865 covers
23/32≤Q≤47/64, hence Q>47/64 using CHARGED_WEIGHT.
Use the same interval conventions as that checker. For the
alternative product replace B by its upper bound throughout
(the initial denominator inequality remains true) and choose
M equal to that bound plus each listed shift. Use lower z in
the positive term. Each refinement uses upper D, upper K and
lower positive-part deficit to update W from the fixed W₀.
An extended run to 3/4 hit the width guard near
(p,Q,b,Δ)=(.096622,.749999,.078857,.006397).
This gives no exclusion for the full extended range.
