# Review the four-cost separation

The claim is a counterexample to the four-cost specialization of Bellam v2's Conjecture 8 *as stated with its specified buyer support*. The guarantee over all four-cost sellers is less than 419/500; the family in Appendix B, even allowing arbitrary weights on its four named buyer values, guarantees at least 419/500. The strict upper witness uses five buyer values with the same seller parameterization. This result does not determine the true guarantee and does not refute the possibility that the seller parameterization alone is extremal when paired with unrestricted buyers.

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

