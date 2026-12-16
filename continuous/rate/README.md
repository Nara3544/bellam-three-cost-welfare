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

This is an asymptotic theorem, not an exact formula or an explicit remainder bound at any fixed finite $k$. The unrestricted exact values for $k\geq5$ remain open. Independent proof audits and numerical replays are included; external peer review has not been completed.
