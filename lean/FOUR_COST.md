# Four-cost counterexample in Lean

Branch `lean-four-cost-counterexample`, stacked on `lean-end-to-end-three-cost`.
Source of the mathematics: `../four-cost/PROOF.md` §3. Only the four-cost case is
covered; five or more costs, general distributions and rates are out of scope.

## What is proved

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

## What is not proved yet

The comparison with the paper's four-cost value needs the other side of PROOF.md:

* **Family lower bound** (PROOF.md §1–2): for the Appendix B seller
  parameterization and *every* weight vector on the four buyer values `w, c, d, H`,
  some reserve gives ratio `≥ 419/500`. This needs the polynomial certificate (P)
  on `[0,1]^4`, the best-response classification at the four reserves, the
  `Z₀, Z₁, Z₂` algebra including the coefficient-dropping induction, and
  averaging over the randomized reserve. Status: see the section below, which
  lists the files and lines that exist.
* The η-perturbation for other tie rules (PROOF.md §3, last paragraph) is not
  formalized; everything here is in the adverse tie convention.
* The exact value of the corrected four-cost guarantee is not claimed.

So the Lean statement proved today is `γ₄ ≤ ρw < 419/500`. The claim
"below the Appendix B family's value ρ₄" additionally needs `419/500 ≤ ρ₄`.

## Reproduce

```
cd lean
SKIP_CACHE=1 bash verify_four_cost.sh   # omit SKIP_CACHE where the mathlib cache is reachable
```
