# Sharp asymptotic for finitely supported sellers

In the adverse-tie, true-welfare model, let $\gamma_k$ be the sharp guarantee with at most $k$ seller costs and $\Gamma$ the [unrestricted sharp guarantee](../global/README.md). Then
`gamma_k = Gamma + C/k + o(1/k)`, with
`0.14064679549108666 < C < 0.14064679549108667`.

- [Unrestricted asymptotic proof and exact coefficient formula](LIMIT.md)
- [Equal-revenue staircase upper bound](ER-MESH.md) and [independent derivation with an explicit finite buyer](UPPER-AUDIT.md)
- [Independent audit of the unrestricted lower bound](LOWER-AUDIT.md)
- [Numerical enclosure](NUMERIC.md), with two independent standard-library interval implementations and a [derivation of the independent replay](NUMERIC-AUDIT.md)

From this directory, run both replays with Python 3.10+ and without disabling assertions:

```sh
python3 -B verify_coefficient.py
python3 -B verify_physical.py
```

This is an asymptotic theorem, not an exact formula or an explicit remainder bound at any fixed finite $k$. The exact [five-cost](../../five-cost/README.md) and [six-cost](../../six-cost/README.md) values are established separately. For $k\geq7$, individual exact values are not established by this theorem; see [seven-cost status](../../seven-cost/README.md). Independent proof audits and numerical replays are included; external peer review has not been completed.

## Sharper finite-support asymptotics

The [marginal theorem](MARGINAL.md) proves `gamma_k = Gamma + C/k + O(k^-2)` and `gamma_k - gamma_(k+1) = C/k^2 + O(k^-5/2)` with the same `C`. It also controls the spacing of every sufficiently large attaining seller. See [mesh comparison](OPTIMAL-MESH.md) and [independent proof audit](MARGINAL-AUDIT.md). The constants and the starting support size are not effective numerical bounds.

The [second-order theorem](SECOND-ORDER.md) identifies the coefficient of `1/k^2` by continuous integrals and a two-dimensional Hessian; see the [independent audit](SECOND-ORDER-AUDIT.md). The [independent numerical enclosure](SECOND-COEFFICIENT.md) puts the coefficient of `1/k^2` between `0.0466036039512924` and `0.0466036039512926`. The asymptotic result does not supply an effective finite-support threshold.

The [cubic remainder theorem](CUBIC-REMAINDER.md) controls the error after the second-order term by `O(k^-3)` and also sharpens the node-spacing and one-step estimates. See the [independent audit](CUBIC-REMAINDER-AUDIT.md). This is not a third-order coefficient.

The [all-orders theorem](ALL-ORDERS.md) constructs an asymptotic expansion to every fixed order and proves that each fixed alternating finite difference is eventually positive. See the [independent audit](ALL-ORDERS-AUDIT-BYPASS.md). This is not a convergent series or a common threshold across all difference orders.

## Exact shape for sufficiently large finite support

[Every attaining seller is eventually an exact equal-revenue staircase](THEOREM.md) with the canonical one-high attaining buyer. First [all nodes are contacts](CONTACT.md); then no positive-atom profit drops remain. There are independent audits for [contact](CONTACT-AUDIT.md) and [no drops](AUDIT.md). The threshold is not effective. Exact small-support results come from separate proofs, not from the eventual theorem.

[Eventual uniqueness](EVENTUAL-UNIQUENESS.md) proves that for sufficiently large support the adverse extremizing pair is unique up to a common scale. See the [independent audit](EVENTUAL-UNIQUENESS-AUDIT.md). It supplies no numerical threshold or claim for the remaining individual small support sizes.

For sufficiently large support, [positive-rank seller masses increase](EVENTUAL-MASS-ORDER.md) and the [successive price widths form a strictly concave sequence](MESH-SHAPE.md). These describe the eventual optimal staircase, not every instance or any stated small support size.

## One-dimensional reduction inside the staircase family

With the hazard vector fixed at any finite support size, the [true equal-profit staircase welfare ratio has a unique minimizing switch](TRUE-RADIAL.md), with an explicit lower bound on the loss from moving away from it. This is a family theorem, not an unrestricted sharp guarantee.

[Attainment and strict support improvement](FAMILY-INTERIOR.md) hold for this staircase family at every finite size. The proof combines strict activation of all interior optima with [last-hazard refinement](LAST-SPLIT.md). It does not claim that the unrestricted optimum lies in the family.

## Sharp buyer support

[Sharp buyer-support theorem](SHARP-BUYER-SUPPORT.md) with [independent audit](BUYER-AUDIT.md): the joint worst-case infimum requires at least `1 + 2^(k-2)` buyer values for `k = 2, 3, 4, 5, 6` and for all sufficiently large `k`. This is not a uniform bound for each fixed non-extremal seller, and is not proved for all remaining intermediate integers. In the adverse convention the full extremizing pair at five and at six costs is unique up to common positive scale, by the equality classification and the respective audited family minimizers.
