# Independent audit of the second-pair ordering lemma

**Verdict:** Verified as a computer-assisted structural lemma for the equal-profit threshold tree, not as a theorem about all eight-cost seller distributions. No mathematical gap was found in the new swap step. The implication for a hypothetical sub-milestone minimizer uses the earlier interior-attainment and scalar-domain results at baseline `966b7b1`; the implication `a₀<a₁<a₂` also uses the existing first-pair result. No assumption that unrestricted extremizers are diagonal is made or proved here.

## Mathematical checks

1. The normalized edge recurrence was matched against [the baseline implementation](../adjacent_gate.py). For an unchanged high-rank prefix the prefix sums depend on the pair through its sum, and gap products either skip both or neither unless the path enters the pair. If it jumps directly to rank 0, the product is unchanged because it includes both. The six potentially changed completions are the three listed pair paths, each with or without a final edge to rank 0. This gives exactly the local contributions in the README, including the distinct inherited state `u+(1-u)z₂` after a rank 2 to rank 0 jump.
2. Direct substitution into the root paths gives `h(u,v,0)=u/d+dv/[(d+u)(d-bu)]` and `g(u,v,0)=u+v+buv/(d+u)`. Independent symbolic subtractions reproduced both root identities. The telescoping product for a nonroot prefix leaves its denominator minus outgoing gains equal to `d+u+v+1-t`. Every internal edge cancels the incoming denominator-weight term of exactly its child. Root gain `S` is the only remainder. The margin `(1-b)U-S = 1-A+b(u+v)+(1-b)uv > 0` is explicit.
3. In the coefficient certificate all cleared denominators are positive: `d>0`, `ell=b/d∈(0,1)`, and the inherited states satisfy `0≤sᵢ<1` on the stated domain. Division by `uv(u-v)` is exact. For each bounded coordinate the rational substitution covers the half-open interval with positive clearing factors, and limits include its upper endpoint. The untransformed `d` is positive. The integer-domain guard prevents quiet truncation through conversion to Python integers. Each script fails if Python disables assertions.
4. At equality, quotienting by `u-v` before taking the limit is essential: the swap alone is the identity there. Smoothness holds on the open hazard domain since every tree denominator is positive. The strictly negative/positive bounds survive quotienting, and `q,A,M` have zero derivative in the antisymmetric direction. Independent checks also evaluated actual directional derivatives using the baseline exact dual-number tree, including at the upper pair cap and with `b>0.3`.

## Independent cross-check of the H bound

A second derivation bounds each local `Δh(t)` by `(-Δh(0)) T(t)` instead of `R T(t)). It clears factors using `d=r+b` and transforms `b,u,v,t` directly. The expression is not the same polynomial as the main proof; it is valid for `0<b≤3/10`, which is enough for the actual candidate domain. The polynomial can extend to `r=0`, but the rational assertion here is for `r>0` only. All 771,535 nonzero coefficients of the transformed polynomial are positive. Replay this alternative (not needed by the main lemma):

    python3 -B second_pair_root_cert.py

A second derivation for G removes rank 0 and uses radial coordinate `d` for the shorter tree. At a prefix the weighted state of the rank-0 children is `(u-z₁)+(v-z₂)-d(w₁+w₂+w₃)`: the terms `w₂ u z₂=w₃(d+z₃)` cancel. The first two gains are symmetric, hence `ΔG_full=ΔG_short-bd ΔH_short`. The previously proved first-pair formulas applied to the shorter tree give the required signs (`ΔG_short>0` here because higher ranks exist). This corroborates the main standalone G polynomial without relying on a separate numerical estimate.

## Replay results

Cloud execution, Python 3.12.16 and SymPy 1.14.0, assertions on:

| Check | Observed outcome |
|---|---|
| Main H and G certificates | 284,750 and 31,513 positive nonzero integer coefficients |
| Exact rational tree/flow regression | All 60 configurations passed |
| Independent root-scaled H certificate | 771,535 positive nonzero integer coefficients |
| Independent symbolic root identities | Both passed |
| Independent equality-direction regression | All 50 exact baseline dual-number configurations passed |
| `-O` fail-closed check | All three scripts exited with error |
| Baseline finite hazard and flow gates | 2,542 / 13,256 retained cells; `A≤403/512`, `aᵢ<3/10` confirmed |
| Baseline first-pair coefficient check | 3,359 coefficients checked with none negative |

The coefficient certificates prove signs over continuous parameter ranges; the sample checks are diagnostic only. These checks do not constitute formal verification of the welfare model or a re-audit of the entire eight-cost development.
