# Ordering the second adjacent pair in the equal-profit tree

This is a computer-assisted lemma for the **equal-profit diagonal family**, at [baseline `966b7b1`](https://github.com/Nara3544/bellam-three-cost-welfare/tree/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab). It does not prove a lower bound of 81.9612% for every eight-cost seller or determine the unrestricted eight-cost guarantee.

**Lemma.** Number the positive hazards from zero. In the normalized tree of [adjacent_gate.py](../adjacent_gate.py), take `r > 0`, positive hazards in `(0,1)` with sum `A < 1`, and `u = a₁ > v = a₂` with `u ≤ 3/10`. Swapping `u,v` strictly decreases the total nonroot weight `H` and strictly increases normalized gain `G`, so it strictly decreases the welfare odds `K = B/L`. At equality `u = v > 0` the directional derivative of `K` in direction `(-1,+1)` on the pair is strictly negative. Here `b = a₀ > 0` has no separate cap. At a hypothetical interior minimizing eight-cost diagonal below the milestone, [DIAG_STATIONARY §10](../DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) supplies these constraints. Combined with the existing first-pair lemma of [FIRST_PAIR_WEIGHT](../FIRST_PAIR_WEIGHT.md#10-aggregate-proof-via-the-outgoing-flow), the first three hazards must satisfy `a₀ < a₁ < a₂`. No restriction on the order of the remaining four is obtained here.

## Proof

At a node `(j,z)` of weight `w`, an outgoing edge to rank `i < j` has state `zᵢ = aᵢ(1-z) ∏_{i<l<j}(1-a_l)`, normalized gain `aᵢ-zᵢ` per unit entering weight, denominator `Dᵢ = r + Σ_{l<i}a_l + zᵢ`, and child weight `w(aᵢ-zᵢ)/Dᵢ`. The root has state 1 and weight 1. The total `H` sums child weights; `G` sums child weights times their denominators. Both are positive because the root edges have positive gain.

**Decomposition.** Set `d = r+b`. Partition paths by their maximal prefix using only ranks ≥3. Its final state `(j,z)`, weight `w`, and `t = (1-z)∏_{3≤i<j}(1-aᵢ)` are invariant under the swap. An edge directly from such a prefix to rank 0 also stays fixed, because its skipped product contains both pair members. The changed completions that first enter the pair are rank 1, rank 2, and rank 2 then rank 1. Their states and weights relative to `w` are

    z₁ = u(1-v)t,    z₂ = vt,              z₃ = u(1-vt)
    w₁ = (u-z₁)/(d+z₁),   w₂ = (v-z₂)/(d+u+z₂),   w₃ = w₂ u z₂/(d+z₃).

Each completion can gain one terminal child at rank 0. Write `(s₁,s₂,s₃) = (z₁,u+(1-u)z₂,z₃)`. The gain and denominator of that child are `b sᵢ` per unit pair weight and `d-b sᵢ`. The pair's contribution to `H`, including these children, per unit prefix weight is `h = Σᵢ wᵢ/(1-(b/d)sᵢ)`. Its contribution to `G` is `g = (u-z₁)+(v-z₂)+w₂u z₂+bΣᵢ wᵢsᵢ`. The direct terms `(u-z₁)+(v-z₂) = (u+v)(1-t)+uvt` are symmetric. Write `Δ` for swapped minus original, so the total changes are the weighted sums of `Δh(t)` and `Δg(t)`.

**Local bounds.** Put `U=(1-u)(1-v)`, `R=uv(u-v)/(d(d+u)(d+v))`, and `T(t)=(d+u+v+1-t)/U`. The accompanying exact coefficient certificate proves `Δh(t) ≤ R T(t)` and `Δg(t) ≥ -bd R T(t)` for `0 ≤ t ≤ 1`. In the certificate set `ell=b/d ∈ (0,1)` and regard `ell,d,u,v,t` as independent. After clearing positive denominators and exactly dividing by `uv(u-v)`, let `C_H/D_H` and `C_G/D_G` be the resulting quotients of the two differences. The polynomials to show nonnegative are

    (d+u+v+1-t)D_H - d(d+u)(d+v)U C_H,
    ell*d*(d+u+v+1-t)D_G + (d+u)(d+v)U C_G.

For each bounded variable `y` of degree `D`, substitute `y=c z/(1+z)` and clear the positive denominator, where `c=3/10` for `u,v` and `c=1` for `ell,t`. All remaining coefficients are nonnegative integers, including in the untransformed variable `d`. Continuous extension gives the upper endpoints of the bounded coordinates; `d>0` is retained. The coefficient computation proves the polynomial signs over the entire stated domain, not merely at selected samples.

**Root and aggregation.** At the root `t=0`. Substitution gives

    Δh(0)/R = -1 + b d [d-b(d+u+v)]/[(d-bu)(d-bv)] ≤ -(1-b),
    Δg(0)   = bd R.

For the inequality, `(d-bu)(d-bv)-d[d-b(d+u+v)]=b d²+b²uv>0`. For any nonempty high-rank prefix, its denominator minus the sum of its outgoing normalized gains to ranks ≥3 equals `d+u+v+1-t`: telescope `Σ_{3≤i<j} aᵢ∏_{i<l<j}(1-a_l)=1-∏_{3≤l<j}(1-a_l)`. Multiply by `w` and sum over nonempty prefixes. Each internal edge cancels the matching child-weight-times-denominator, leaving the sum of root gains to ranks ≥3, namely `S=A-b-u-v`. Thus the weighted sum of `T` over nonempty prefixes is `S/U`. Since `S < 1-b-u-v ≤ (1-b) U`,

    ΔH ≤ -R(1-b-S/U) < 0,
    ΔG ≥ bd R(1-S/U) > 0.

**Odds and equality.** At fixed `r`, write `x=1/(1+r)`, `q=∏ᵢ(1-aᵢ)`, `M=1-q(1+xA)>0`, `B=1+MH`, and `L=qxG`. For positivity, `1/q≥∏ᵢ(1+aᵢ)≥1+A>1+xA`. A swap does not change `q,A,M,x`, so the two strict signs imply a strict decrease of `K=B/L` and of `K/(1+K)`. At equality divide both bounds by `u-v>0` before taking the limit: `R/(u-v)>0` in the limit, and the strict margins above persist. By smoothness these limits are `(∂ᵥ-∂ᵤ)H` and `(∂ᵥ-∂ᵤ)G`. The differential of `q,A,M` in this direction vanishes at equality, so the differential of `K` is strictly negative. Thus neither an inversion nor equality can hold at the stated interior minimum.

## Reproduction

From this directory, use Python 3.12 with SymPy 1.14.0 and assertions enabled:

    python3 -B second_pair_cert.py
    python3 -B second_pair_replay.py

The certificate must pass exactly 284,750 nonzero coefficients for the H polynomial and 31,513 for G, with every retained coefficient positive. The replay separately checks the root identities, flow identity, and literal full-tree decomposition at 60 deterministic exact rational configurations. This is a regression test, not a substitute for the analytic decomposition or full-domain coefficient proof. See [AUDIT.md](AUDIT.md) for the independent replays and scope checks.
