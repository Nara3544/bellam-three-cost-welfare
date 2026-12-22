# Excluding short live suffixes across support sizes

For an attaining adverse-tie seller with an inactive prefix, the same
five eight-cost comparison certificates apply in the following bands.
Under the inherited attainment, block transfer and aligned majorant
hypotheses, there must be **at least five live positive ranks for every
k ≥ 9**, and **at least six for every k ≥ 16**. All-inactive sellers have
zero high score. The branches with longer live suffixes remain open
under this argument.

| Costs k | Witness cap T | Live positive ranks excluded |
|---|---:|---:|
| 9 | 4.48146 | 1–4 |
| 10–11 | 4.433 | 1–4 |
| 12–13 | 4.4 | 1–4 |
| 14–15 | 4.335 | 1–4 |
| 16 | 4.293 | 1–5 |
| 17–19 | 4.277 | 1–5 |
| 20–23 | 4.236 | 1–5 |
| ≥24 | 4.2 | 1–5 |

## A uniform bound for the aligned mean

Use the [aligned majorant notation](../../nine-lab/general-inactive-transfer/README.md).
There are r live ranks and j=k−1−r inactive positive ranks. Write
F for the probability of the whole inactive prefix, including cost
zero, C=1/F, q₀=f₀, Q=q₀/F, η=1−Q, b=c_j, and μ for the mean
conditional on that prefix. Here q₀ differs from the aligned
majorant's q=F. The live hazards sum to a, and their survivals multiply
to F. By Bernoulli or expansion of the reciprocal survival product,
C≥1+a.

Let m′=M′/F=C−1−S+μ be the aligned mean in F units. The aligned first
cutoff s≥b and ordered aligned profits Y_i≤1−s imply
S=Σa_iY_i≤(1−b)a. Since μ≤ηb and b>0,

```
m′ ≥ C−1−a+ba+μ ≥ b(C−1)+μ,
μ/m′ ≤ η/(C−1+η).
```

At the actual odds K<T, the high equality and local score cap K+1
give C≤(K+1)z, with original gain z≤a by LIVE_BLOCK. Combined with
C≥1+a this gives C≥(K+1)/K>1+1/T. BLOCK_TRANSFER gives q₀>69/200
for an inactive attaining seller. Therefore
η=1−q₀ C<1−(69/200)(1+1/T). The last ratio above increases in η
and decreases in C, so

```
μ/m′ ≤ (131T−69)/(131T+131) = f(T).
```

For each aligned bracket the coefficient w A U_i/(m′D_i) in the
original transfer is at most μ/m′. Indeed w=μ, A=1−μ/s and
A U_i≤U_i−μ≤D_i. This bound is uniform in both rank counts.

## Applying a fixed certificate

Take T₀=454362/100000 and j₀=7−r. The existing eight-cost comparison
certificate gives B(T₀,j₀)≤1 on the aligned coordinates. For r≤4
use the certificates cited in the [nine-cost transfer](../../nine-lab/general-inactive-transfer/README.md).
For r=5 use the archived complete cube and its documented coverage.
[Five-live transfer and dependencies](../../nine-lab/five-live-transfer/NINE_FIVE_LIVE_TRANSFER.md)

Put p_j=(j/(j+1))^(j+1), e₁=p_jT−p_{j₀}T₀, e₂=p_jT²−p_{j₀}T₀²,
and δ=T₀−T>0. The new-minus-old bracket is
−δ(1+G_i/D_i)+(μ/D_i)(e₂ A U_i/m′−e₁).

* If e₁<0 then e₂=e₁T−p_{j₀}T₀δ<0. Activation implies
  A U_i/m′>1/T. Hence the parenthesis is at most
  e₂/T−e₁=−p_{j₀}T₀δ/T<0.
* If e₁≥0 then the bracket is at most −δ+max(e₂,0)f(T).

It suffices to use the largest p_j in a band for the second test.
If that upper value already gives e₁<0, all cases use the first test.
The function (x+1)log(1+1/x) decreases for x>0, since its derivative
is log(1+1/x)−1/x<0. Hence p_j increases to 1/e, below 46/125 by
the degree-six exponential sum at 1. This proves the unbounded band's
coefficient bound. All finite band bounds use the right integer endpoint.

The aligned majorant uses the canonical cap K+1 at the **actual** K.
It follows from top conditioning and strict decrease of the unrestricted
finite-support guarantees. The replacement T in the majorant's
coefficients uses T≥K and the positive first live score as in the
fixed-cap proof. The comparison does not require a certified numerical
lower bound for γ_(k−1) above T/(1+T).
With high score 1, the aligned majorant bounds
1+(T−K)FΣa_iY_i from above. Its strict excess over 1 contradicts the
eight-cost certificate.

## Replay and scope

Run `python3 -B verify_live_count_transfer.py`. It replays the
exact small-support witness audit and the six chord witnesses at
the band starts 12, 14, 16, 17, 20 and 24, then checks the cover
and transfer margins with rational arithmetic. Each cap propagates
from its band start by nesting. The replay imports the existing
witness routines and relies on their established staircase semantics.
It checks the new scalar comparisons. The archived eight-cost cubes
and inherited canonical/attainment lemmas are proof dependencies.

The [independent audit](AUDIT.md) replays every witness and band, checks
the arbitrary-support hypotheses, and spot-checks the inherited
certificates. The reported limits concern this scalar comparison.
