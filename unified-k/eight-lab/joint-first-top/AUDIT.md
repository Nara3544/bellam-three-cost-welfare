# Independent audit: joint first/highest-hazard convexity

**Scope.** A regional structural reduction for the true equal-profit staircase family at fixed comparison odds \(K=204903/45097\). Neither the proof nor the checkers establish a global lower bound within the family or over unrestricted eight-cost sellers.

## Analytic audit

- **Exact conservation and affine behavior.** Fix the five middle hazards and \(R\), and let \(b\) be the highest hazard. The only suffix term that changes with \(b\) is the highest root branch. Its incoming gain is \(b\) and all of its internal coordinates and denominators depend on the middle prefix and \(R\) only. The suffix sums are therefore affine in \(b\). The exact first-rank conservation law \(e=L-RH_s\) gives \(e_b=1-Rh\), and positivity of the entire new branch gives \(0\le e_b\le p/(R+p)\). Appending a first leaf to a nonroot suffix node uses \(0\le\ell_i\le L\), while the old root has \(\ell=1\) and is handled separately by denominators \(r=R-u\). This verifies the lower/upper bounds on \(H,H_u,H_{uu},H_b,H_{ub}\), and the separately affine identity \(G_{ub}=e_b\).
- **Signed Hessian.** Differentiating at fixed \(R,v\) gives \(d_b=C_b-1>0\), \(d_u=C_u\), \(d_{ub}=C_{ub}\) and the stated cross term. Activation is used to upper-bound only its potentially positive \(dH_{ub}-K e_b\) term by \((KrR/X^2-K)^+\bar e_b\). If the actual cross entry is negative, its absolute magnitude is at most \(K\bar e_b\); if nonnegative, it is controlled by the positive affine envelope. Checking both cases prevents an invalid direct squaring of a one-sided bound.
- **Common middle product.** The exact leading coefficient is \(C_u(4C/(1-u)-C_u)/(1-b)^2\), evaluated at one actual \(Q\). For comparison the code subtracts \(2C_u\) inside the bracket, a conservative lower bound even before interval enclosing it. The coarse branch can use separate outward bounds on the linear and constant coefficients of the actual polynomial: lower-enclosing each coefficient and evaluating on \(1+H\ge1+H_{\rm lo}>0\) is sound even if actual coefficient extrema occur at different \(Q\). The fallback subdivides the full allowed \(Q\) interval into eight overlapping closed pieces rather than assigning its terms independent point values. Positivity and a nonnegative derivative at \(1+H_{\rm lo}\), with nonnegative leading coefficient, suffice for every larger \(H\); no upper bound on \(H\) or unproved sublevel condition is needed.
- **Cover and convexity.** The closed four-dimensional scalar cover contains the chamber by \(u\ge A/40\) and \(u\le A/7\le b\). Its linear exclusions and activation exclusions are conservative; every accepted leaf passes both signed Hessian tests. After fixing \(v,R\), the activation set is a sublevel of a strictly convex \(C\) minus an affine rate. Its intersection with the bounded closed linear region is convex and compact because \(u\ge177/20480\), \(r\ge19/1000\), and the remaining denominators are bounded away from zero in each fixed chamber. A continuous strictly convex residual has a unique attained minimizer only when the chamber is nonempty, including a possible single point or boundary minimizer. No statement is made about arbitrary five-hazard vectors outside the premises or minimization at variable comparison odds.

## Replays

- C++ exact outward dyadic cover: separately replayed with the reported counts.
- Independently implemented Python integer cover, using the same scalar inequalities but separate interval primitives and unbounded integers: all four-dimensional boxes replayed, with the exact same counts. Run `python3 -B verify_joint_first_top_dyadic.py`. It is slower than the C++ program; coefficient rounding switches can be checked directly near the integer-grid operations.
- Separate exact physical-tree Taylor regression: all 80 qualifying bivariate jets passed the stated analytic inequalities. Run with assertions enabled. This confirms many identity and bound instances but does not replace the whole-domain proof.

Both cover implementations give 6,688 linear exclusions, 7,705 activation exclusions and 61,189 Hessian-positive leaves, for a total of 75,582 terminal boxes from 75,581 splits, maximum depth 24. The sign decisions are integer comparisons, not floating-point samples; no coefficient or box is discarded by a heuristic sign check. In C++, interval products widen before multiplication, and nonpositive reciprocal denominators cannot produce an interval result. Python's separate integer replay does not rely on the C++ width limit.

This is a computer-assisted mathematical result with independent replays, not peer review or full formal verification.

## Source digests

SHA-256 of LF source with one final newline:

| File | SHA-256 |
| --- | --- |
| verify_joint_first_top.cpp | 473e2ba4a5de4449223649adf6bf4c6d75095acb0e498d7f63b2e61644f0abfb |
| verify_joint_first_top_identities.py | 56e1b3b24868b5d6598e19642fb657ecc42b2fb7da3a6f8ec4f5f2a57c930246 |
| verify_joint_first_top_dyadic.py | 03392a90f904289bcd1154450678ffa107c7464bb1ffe66770eac91d51d4730c |
