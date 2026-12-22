# Independent review of the inactive harmonic bounds

## Verdict

No blocking analytic-inequality or interval-direction finding in the reviewed snapshots. There is one nonblocking documentation objection. This was an analytic review; I did not run the long subdivision or `nextafter` replays, so the reported PASS counts are not independently confirmed here.

## Nonblocking objection

1. [PREFIX_RESIDUAL.md:14](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_RESIDUAL.md:14) asserts `B<1` without proof, although the subsequent division by `1−B` depends on it. Add the short justification from the source definitions: the zero-cost atom gives `L_{c_j}=E(c_j)/F≥Qc_j`, hence
   `
   B≤Σ_j(f_j/F)(c_j−h)/(LQc_j)≤(1−Q)/(LQ)<1
   `
   under the inherited `Q>9/20` and `L=111/20`. I verified this inequality; the objection is only to the missing proof.

## Checks with no objection

- [HARMONIC.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HARMONIC.md): the denominator majorization telescopes in the stated direction, AM-GM and the Cauchy quadratic give (1), and the count-free logarithm is smaller than the finite-count `J`. The unused-gain debit correctly gives `Σw_i/y_i≤a′`; upper `z` is used for upper `d`, while lower `z` is used for the debit in upper `a′`. The rectangle calculation gives excess `U²/2+ρU³/6`, and Jensen gives the stated `ρ length³/(6n²)` correction.
- [verify_five_harmonic.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_five_harmonic.cpp): `product5` is a positive-series lower bound for five live ranks. The score update uses lower `J` and upper `budget` in both positions of `a′J/(a′−J)`; the mass update correctly retains `a`. The new cubic term has `6n²=150` and conservative interval endpoints.
- [LEAF_COVARIANCE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LEAF_COVARIANCE.md): `L(y)` is nonincreasing, including at ties; both reversed-covariance steps have the required directions. The two price conditions follow from (1), and the displayed quadratic root is correct. Its lower evaluation uses upper `S` and lower `c,Q`, as stated.
- [PREFIX_RESIDUAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_RESIDUAL.md) and [verify_prefix_residual.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_prefix_residual.py): the transfer excess is at least `(c_j−h)n(v)/L`, yielding `S≥P₀−C/Q+BS`. The activation test is conservatively rearranged as `(1−Q)b≤μ+Qh`. The `a/x` monotonicity checks are made after replacing `a` by its lower bound, and the mean, price-cap, charge, and square-root endpoints are in conservative directions.

## Reviewed snapshots

- `HARMONIC.md`: `e19893c50e1ca5ab77e30af268f55471d2537082fb47aa49c126677bf562226b`
- `LEAF_COVARIANCE.md`: `0d29f75c5b7fd2ed987d3eab768dbb875f0c900f5e1673b5fb8abfe07aebf36a`
- `PREFIX_RESIDUAL.md`: `cc662d4cd1dacd9a738b1a24a461d5e06b9ac97cf0b356eea75cf452be1f1dc9`
- `verify_five_harmonic.cpp`: `169b587c658d26baf46394c9533287351a329475c818c5d24221a0959118b173`
- `verify_prefix_residual.py`: `d1e77c5df40847f0b3e5984f0d1392c67625f6612c67762760d374e27bc72c61`
