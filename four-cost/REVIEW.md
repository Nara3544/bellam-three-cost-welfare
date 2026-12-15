# Review the four-cost welfare results

## Exact guarantee

[SHARP.md](SHARP.md) proves that the infimum over all four-cost sellers and arbitrary independent buyers equals that of the corrected five-buyer family. The exact definition is variational; the independently checked decimal enclosure is
`0.83791557714657033313 ≤ guarantee < 0.83791557714657033314`.
This proof uses the [three-cost pointwise guarantee](../PROOF.md) on the initial reserve interval and Bellam's canonical-reserve lemma. It does not assert uniqueness or cover five or more seller costs. The result is not peer-reviewed or formalized in Lean.

Replay the 14 lower-bound certificates twice, through different integer methods. NumPy is only used with Python-integer object arrays. Then replay the enclosure; this only certifies the family's value, with equality supplied by SHARP.md. Run with assertions enabled.

```sh
cd four-cost
python3 -m pip install -r requirements.txt
python3 -B bellam_k4_corrected_global.py
python3 -B bellam_k4_corrected_independent.py
python3 -B verify_enclosure.py
```

Audit particularly: conditioning the three-cost prefix; the change of maximum cost while preserving which lower bids can win; ordered versus omitted-cost geometry; the early/late supremum bounds; and corner monotonicity followed by comparison to the exact (not rounded) diagonal benchmark. See §8 of SHARP.md for the expected box counts.

## Refutation of the original benchmark

The claim is a counterexample to the four-cost specialization of Bellam v2's Conjecture 8 *as stated with its specified buyer support*. The guarantee over all four-cost sellers is less than 419/500; the family in Appendix B, even allowing arbitrary weights on its four named buyer values, guarantees at least 419/500. The strict upper witness uses five buyer values with the same seller parameterization. This separation alone does not determine the true guarantee and does not refute the possibility that the seller parameterization alone is extremal when paired with unrestricted buyers.

1. Read [the proof and exact witness](PROOF.md), including the perturbation for other tie rules. The unperturbed witness is evaluated using adverse-welfare tie-breaking.
2. Run the standard-library-only Python checks below (Python 3.10+, assertions enabled). The primary proof uses a single polynomial with 127 certified boxes, maximum depth 20. The alternate family proof certifies six polynomials, with 58, 19, 127, 18, 10, and 2 leaves. The exact reserve checks must give a strict separation at 419/500; no floating-point optimizer is trusted.
3. Re-check the arbitrary-weight lower bound (the inactive-branch reduction in the primary proof; explicit sign branches in the alternate) and the uniform perturbation across reserve breakpoints. Read [the alternate derivation](INDEPENDENT.md).
4. Inspect the definition in [Bellam v2, Appendix B](https://arxiv.org/html/2612.03036v2#A2) and its [ancillary family program](https://arxiv.org/src/2612.03036v2/anc/conjecture/family.py). Neither prior code nor its numerical tolerances are inputs to these checkers.

```sh
cd four-cost
python3 -B bellam_k4_exact.py
python3 -B verify_witness.py
python3 -B verify_family.py
```

AI-assisted research note with independently checked derivations and exact scripts. Not externally peer-reviewed or formalized in Lean.

