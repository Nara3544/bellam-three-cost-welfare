# Three-cost welfare in bilateral trade

A computer-assisted proof of the **three-cost case** of Saurav Bellam’s Conjecture 8 ([arXiv:2612.03036v2, Appendix B](https://arxiv.org/html/2612.03036v2#A2)).

For independent, nonnegative buyer and seller values, with the seller supported on three costs, the worst-case guarantee of buyer-offering with a reserve is exactly the paper’s three-point benchmark `rho_3`, approximately **0.8496333061**. The reserve can be chosen to suit the instance. The ratio is expected welfare divided by expected first-best welfare; it is not a profit, trade probability, or fraction of gains from trade.

The proof derives the paper’s remaining inequalities and verifies their polynomial certificates over the full real parameter domain using integer arithmetic. The sharp upper bound comes from the original family, with a perturbation argument for arbitrary buyer tie-breaking. The result does not assume any rounded value for the optimum.

## Independent review

[Start with the reviewer guide](REVIEW.md) for the exact claim, expected outputs, and mathematical audit checklist.

## Reproduce

Using Python 3.10+; standard library only:

```sh
python3 verify.py
python3 verify_independent.py
```

Both commands must exit successfully. They use different transformations of the polynomial certificates. [Proof](PROOF.md) · [Independent audit and upper bound](AUDIT.md).

## Status

Research note, not peer-reviewed. Written with AI assistance and cross-checked by independent AI implementations. This release is a computer-assisted proof; it is **not** an end-to-end Lean formalization. It does not address four or more seller costs or unrestricted seller distributions.
