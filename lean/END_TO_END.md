# Bellam, three seller costs: end-to-end Lean formalization

This branch adds a Lean 4 proof that goes from the bilateral trade model of
[arXiv:2612.03036v2](https://arxiv.org/html/2612.03036v2), §2, to the welfare
guarantee for sellers with at most three costs (Conjecture 8, Appendix B, case k = 3).
It reuses `Bellam3.prop11_premises` and `Bellam3.sharp_analytic_test` from
`BellamThree.lean` and does **not** assume Proposition 11.
It is an independent research artifact, not a peer-reviewed publication.

## Final theorem

```lean
-- BellamMain.lean
noncomputable def guarantee3 : ℝ≥0∞ :=
  ⨅ (S : Seller3) (μ : Measure ℝ) (_ : IsBuyer μ) (_ : 0 < Wfb S μ),
    ⨆ (R : ℝ) (_ : 0 ≤ R),
      ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse S R v (σ v)),
        Wel S μ σ / Wfb S μ

theorem guarantee3_eq : guarantee3 = ENNReal.ofReal rho3
theorem guarantee3_eq_one_sub_Lstar : guarantee3 = ENNReal.ofReal (1 - Lstar)
```

and the two halves

* `three_cost_lower`: for every seller `S` with at most three costs and every
  buyer law `μ`, there is a deterministic reserve `R ≥ 0` such that **every**
  best-response selection gives welfare at least `ρ₃ · (first-best welfare)`.
* `three_cost_upper`: for every `ρ > ρ₃` there are `S`, `μ` with positive
  first-best welfare such that for **every** reserve `R ≥ 0` some
  best-response selection gives welfare ratio `< ρ`.

`rho3 := sInf {1 - λ | λ ∈ Family}` and `Lstar := sSup Family` are the exact
real numbers of the existing development (`rho3_eq : rho3 = 1 - Lstar`).
No decimal value, numerical optimization or floating point is used. Lean proves
the bounds `6825/45478 ≤ Lstar ≤ 1/2`; the decimal 84.96333061% comes from the
repository's Python checks, not from Lean.

## How the model is encoded (`BellamModel.lean`, `BellamReserve.lean`)

| Paper | Lean |
|---|---|
| seller cost with at most 3 points, ≥ 0 | `Seller3`: costs `c : Fin 3 → ℝ`, `c i ≥ 0`, weights `f i ≥ 0`, `∑ f = 1`. Repeated costs and zero weights give the 1- and 2-point cases. |
| buyer value: any law on [0,∞) with finite mean | `IsBuyer μ`: probability measure on ℝ, `μ (Iio 0) = 0`, `∫⁻ ofReal v ∂μ < ⊤`. Atoms and unbounded support are allowed. |
| independence | `Wel` and `Wfb` integrate over `μ` the seller expectation `E S` for each value `v`. |
| positive first-best welfare | hypothesis `0 < Wfb S μ` (and `Wfb_lt_top`). |
| seller accepts when price = cost | `acc S p = E S (fun x => if x ≤ p then 1 else 0)`. |
| buyer offers `p ≥ R` or stays out | action `Option ℝ`: `none` or `some p` with `R ≤ p`. |
| buyer best response, ties against welfare | `BestResponse S R v a`: feasible and profit-maximal; the inner `⨅ σ` takes the worst selection. |
| welfare = value of the final owner | `welfare S v none = E S id`, `welfare S v (some p) = E S (fun x => if x ≤ p then v else x)`; `firstBest S v = E S (max v)`. Not revenue or gains from trade. |
| deterministic reserve, chosen knowing the distributions | `⨆ R` sits inside `⨅ S μ`. Reserve distributions appear only inside the proof. |

Notes for readers:

* Selections `σ` need not be measurable in the statement. `BellamTies.lean` shows this
  changes nothing: the infimum over selections equals the Lebesgue integral of the
  adverse-tie welfare (`iInf_Wel_eq`), which is a measurable function, attained by a
  measurable selection. See "Ties and the paper's expected welfare" below.
* `σ` must be a best response at every value, not only almost everywhere.
  This is harmless because best responses exist for every value
  (`exists_best_response`).
* Values are in `ℝ≥0∞`; integrands use `ofReal`, which only matters on the null
  set `v < 0`.
* No supremum or infimum is assumed to be attained: the lower bound produces an
  explicit reserve, and the upper bound works with every `ρ > ρ₃`.

## Ties and the paper's expected welfare (`BellamTies.lean`)

The paper's expected welfare under adverse ties is `E[min over best responses of welfare]`.
`BellamTies.lean` proves that this is what `guarantee3` measures.

| Lean | Statement |
|---|---|
| `cands S R` | five candidate actions: opt out, or offer `max R x` for `x ∈ {R, c₀, c₁, c₂}` |
| `exists_cand_same` | every best response has a candidate best response with the same acceptance set, hence the same welfare |
| `bestResponse_iff_cands` | a feasible action is a best response iff no candidate earns more |
| `advIdx`, `advSel` | the welfare-minimizing candidate best response, first in a fixed order of the five |
| `measurable_advIdx` | `v ↦ advIdx S R v : Fin 5` is measurable |
| `measurable_advWel` | the adverse welfare `v ↦ welfare v (advSel S R v)` is measurable |
| `advSel_best`, `advWel_le` | `advSel` is a best response, and its welfare is at most that of **every** best response |
| `iInf_Wel_eq` | `⨅ σ (best responses), Wel S μ σ = ∫⁻ v, ofReal (advWel S R v) ∂μ` |
| `guarantee3_eq_adverse` | `guarantee3 = ⨅ S μ, ⨆ R ≥ 0, (∫⁻ ofReal (advWel S R v) ∂μ) / Wfb S μ` |

So the minimum over the (possibly infinite) set of best responses is attained among
finitely many candidates, the choice is measurable, and the lower integral in `Wel` is
an ordinary Lebesgue integral of a measurable function at the adverse selection.

## Proof map

1. `BellamModel.lean`: the trade model, existence of best responses, laws with
   the same distribution (`SameDist`) and affine maps (`affine`).
2. `BellamPointwise.lean`: loss bound for each buyer type against a
   deterministic reserve, for 3-point (`mk3_loss`, using (9), (10) and the
   boundary of `N`), 2-point (`mk2_loss`) and 1-point (`mk1_loss`) sellers,
   including endpoints, atoms and ties.
3. `BellamReserve.lean`: reserve laws as Stieltjes measures of the capped
   right limit of `N` (`mkResLaw`), certificates, and `cert_lower`, which averages
   over the reserve law and extracts one deterministic reserve.
4. `BellamCert.lean`: certificates for normalized sellers (`cert_mk3` from
   `prop11_premises`, `cert_mk2`, `cert_mk1`), transfer by same distribution and
   by shifting by the least cost and scaling (`cert_sameDist`, `cert_affine`),
   and classification of every `Seller3` (`cert_all`).
5. `BellamUpper.lean`: the three-type buyer for the three-point family and an
   adversarial selection for every reserve (`fam_upper`).
6. `BellamMain.lean`: `three_cost_lower`, `three_cost_upper`, `guarantee3_eq`.

## Reproduce

```bash
cd lean
bash verify_end_to_end.sh            # or SKIP_CACHE=1 when the mathlib cache host is unreachable
```

The script prints the toolchain versions, runs `lake build BellamMain BellamTies`, the
existing `Audit.lean`, and `EndToEndAudit.lean`, checks that the four main
theorems and the five tie theorems depend only on `[propext, Classical.choice, Quot.sound]`,
and greps for `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by` and `unsafe`. The original `bash verify.sh` still checks
`prop11_premises`. Toolchain: Lean 4.24.0, mathlib `f897ebcf72cd` (v4.24.0).

## Not covered

The four-cost counterexample, k ≥ 5, general distributions and convergence rates
are not part of this formalization. While preparing this branch the paper's own
HTML could not be fetched (the fetch tool hit a rate limit), so the statement was
compared with this repository's README.md, AUDIT.md, PROOF.md and
SECOND_DERIVATION.md, and by an independent reviewer reading the Lean source.
