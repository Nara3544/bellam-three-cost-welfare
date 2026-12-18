# Four costs in Lean: counterexample, family lower bound and comparison with ρ₄

Branch `lean-four-cost-counterexample`, stacked on `lean-end-to-end-three-cost`.
Source of the mathematics: `../four-cost/PROOF.md` §1–3. Only the four-cost case is
covered; five or more costs, general distributions and rates are out of scope.

## The counterexample

`Bellam4Model.lean` defines a seller with `k` cost points (`BellamK.Seller k`), the
same buyer-offer game as the three-cost files (the seller accepts when the offer
equals the cost, the buyer's best responses are taken with the tie least
favourable to welfare, welfare is the final holder's value), and

```
BellamK.guarantee k =
  ⨅ seller S, ⨅ buyer law μ (independent, nonnegative, finite mean), 0 < W*(S, μ),
    ⨆ reserve R ≥ 0, ⨅ σ best response at every value, W(S, μ, σ) / W*(S, μ)
```

`Bellam4Witness.lean` builds the exact rational witness of PROOF.md §3: seller
costs `0, 12/25, 3/4, 1` with cumulative probabilities `44/71, 275/392, 44/53, 1`
and five buyer values `1/4, 2787/6272, 12/25, 3/4, 20/9`. For **every** reserve
`R ≥ 0` it exhibits a best response (adverse ties) with
`W ≤ ρw · W*`, by an exhaustive case split on `R` (each interval and endpoint is
a separate Lean case, no grid).

| Theorem | Statement |
|---|---|
| `BellamK.W4.witness_upper` | `∀ R ≥ 0, ∃ σ best response, Wel ≤ ofReal ρw * Wfb` |
| `BellamK.guarantee_four_le` | `guarantee 4 ≤ ofReal ρw` |
| `BellamK.ρw_lt` | `ρw < 419/500` |

with `ρw = 4778825234814511301338273 / 5702914156402129919923873 ≈ 0.837962`.
All three depend only on `propext, Classical.choice, Quot.sound`. All arithmetic
is exact (`norm_num`, `linarith`, `nlinarith` over ℚ-literals); no decimals.

## The Appendix B family lower bound

`Bellam4Family.lean` formalizes PROOF.md §1–2 in the same trade model.

* `BellamK.Fam.Par`: parameters `w c d H` with `0 ≤ w < c < d < 1 < H`.
* `Par.seller`: costs `0, c, d, 1` with cumulative probabilities
  `F₁ = (H-1)/(H-w)`, `F₂ = (H-1)/(H-c)`, `F₃ = (H-1)/(H-d)`, `F₄ = 1`.
* `Par.buyer π`: weight `π i` on the values `w, c, d, H`. The weights are
  **arbitrary** (nonnegative, summing to one, zeros allowed); they are not the
  paper's equalizing weights.
* `famValue = ⨅ P, ⨅ π, ⨆ R ≥ 0, ⨅ σ best response, Wel / Wfb`, with the same
  adverse-tie infimum over best-response selections as `guarantee`.

The proof has these parts (all files compile with no `sorry`):

| File | Content |
|---|---|
| `Bern4Defs.lean` | the polynomial (P) of PROOF.md §1 |
| `Bern4Boxes.lean` | 83 Bernstein boxes (degrees `(5,4,3,4)`, depth ≤ 20), each checked by `decide +kernel`. PROOF.md's checker splits coordinates in cyclic order and needs 127 boxes; here the split coordinate is chosen per box, which gives 83. Any subdivision whose leaves all pass proves the same inequality. |
| `Bern4Identity.lean` | `Ppoly_nonneg`: (P) ≥ 0 on the closed cube `[0,1]^4` |
| `Bellam4Alg.lean` | `Z₀, Z₁, Z₂`, `ineq_one` (inequality (1), with the coefficient-dropping induction), `Z₀ ≤ Z₁ ≤ Z₂ ≤ 1`, the loss bound of buyer `d` |
| `Bellam4Family.lean` | the family model, the coordinate identities, best responses at the four reserves `0, (t+c)/2, (c+d)/2, (d+1)/2`, averaging, and the measure-level statements |

The best-response lemmas cover every best response, so they hold under the adverse
tie rule and under any other: `wel_w0`, `wel_c_low`, `wel_d_low`, `wel_d_mid`,
`wel_H0`–`wel_H3`, and `wel_ge_M` (a buyer never pays more than its value). The
reserve is chosen by `avg4`: a convex combination is at most its largest term, so one
of the four deterministic reserves is at least as good as the randomized one.

| Theorem | Statement |
|---|---|
| `BellamK.P4.Ppoly_nonneg` | (P) ≥ 0 on `[0,1]^4` |
| `BellamK.P4.ineq_one` | `p x (a Z₀ + b Z₁ + g Z₂) ≤ 81/500` on `[0,1)^3 × [0,1]` |
| `BellamK.Fam.Par.family_lower` | for every `P` and weights `π`, some `R ≥ 0` gives `ofReal (419/500) * Wfb ≤ Wel` for every best-response selection |
| `BellamK.Fam.famValue_ge` | `ofReal (419/500) ≤ famValue` |
| `BellamK.Fam.guarantee_le_famValue` | `guarantee 4 ≤ famValue` (family members are admissible instances) |
| `BellamK.Fam.separation` | `guarantee 4 ≤ ofReal ρw ∧ ofReal ρw < ofReal (419/500) ∧ ofReal (419/500) ≤ famValue` |
| `BellamK.Fam.guarantee_lt_famValue` | `guarantee 4 < famValue` |

All of these depend only on `propext, Classical.choice, Quot.sound`.

### Direct comparison with the paper's ρ₄ (`Bellam4Rho.lean`)

`rho4` is Bellam's four-cost value written in Lean: the worst case over the Appendix B
family with `0 < w < c < d < 1 < H` of the best deterministic reserve's welfare ratio,
adverse ties, with the buyer masses that equalize the reserve regimes. The masses are those
of `ALL-K.md` (1) for `k = 4`, in coordinates with `H = 1` (`Par.eqMass`):
`b_H = 1`, `b_d = x g / D`, `b_c = x b / C`, `b_w = x a (1 + b · b_d) / A`.

| Theorem | Statement |
|---|---|
| `BellamK.Fam.counterexample_below_rho4` | `guarantee 4 ≤ ρw ∧ ρw < 419/500 ∧ 419/500 ≤ rho4 ∧ guarantee 4 < rho4` |
| `BellamK.Fam.counterexample_below_any_rule` | the same `ρw < 419/500 ≤ rhoOf π` for **every** rule `π` giving probability weights on `w, c, d, H` |
| `BellamK.Fam.famValue_le_rhoOf` | `famValue ≤ rhoOf π` for every such rule |
| `BellamK.Fam.ρw_decimals` | `0.837961 < ρw < 0.837962` (Bellam: "about 0.837962") |

The comparison is exact: no decimals or numerical optimization enter it, and
`ρw = 4778825234814511301338273 / 5702914156402129919923873`. The proof is light. It only
needs `famValue_ge` and the fact that the equalizing masses are nonnegative weights, so
it reuses the built Bernstein certificate and does not re-run it.

Two points of scope:

* The paper's text was not available to this session (arXiv was blocked). The equalizing
  masses are taken from this repository's `ALL-K.md` §1, which states the paper's
  interpretation and its ancillary `family.py`. `counterexample_below_any_rule` covers any
  other reading of the weights.
* `rho4` is stated as the best-reserve ratio of the equalized instance. The paper's closed
  form `B/(B+L)` for that ratio (that the equalized loss is the minimum over reserves) is
  not formalized. Nor is the decimal `ρ₄ = 0.838336`; only `ρ₄ ≥ 419/500 = 0.838` is proved.

## What is not proved

* The η-perturbation for other tie rules (PROOF.md §3, last paragraph) is not
  formalized. The counterexample (`guarantee_four_le`) is in the adverse tie
  convention. The family lower bound holds for every tie rule, since it bounds every
  best response.
* The exact value of the corrected four-cost guarantee is not claimed. The
  counterexample shows only that the true value is below `419/500`.
* Five or more costs, general seller distributions and rates are out of scope.

## Reproduce

```
cd lean
SKIP_CACHE=1 bash verify_four_cost.sh   # omit SKIP_CACHE where the mathlib cache is reachable
```

The script builds `Bellam4Witness`, `Bellam4Family` and `Bellam4Rho`, prints the statements, checks
that the ten main theorems depend only on the three standard axioms, and greps for
`sorry`, `admit`, `axiom`, `native_decide`, `implemented_by` and `unsafe`. Building `Bern4Boxes` takes about 4–5 minutes on 4 cores
and peaks near 9.5 GB of memory (kernel evaluation of the 83 boxes).
