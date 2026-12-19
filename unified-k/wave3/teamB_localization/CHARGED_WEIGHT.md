# Charging the required prefix score

Use THREE_LIVE notation with arbitrary live count and let G⁺
be any upper bound on G. Write J for the total incoming
gain times score over all prefix edges, with parent weights
and gains in F units. The following tests hold simultaneously:

    J ≥ max(C+dW−K G⁺, (1−Q)h C(1+H)/Q),
    H ≥ W + J/[(b−μ)n(b)].

The first lower bound counts only prefix edges out of live
nodes using exact cancellation there. The second uses all
prefix edges by summing BLOCK_TRANSFER before bounding the
child scores, as in GEOMETRIC_WEIGHT. Each retained prefix
child has L_v≤b−μ and n_v≤n(b), proving the weight bound.
Here b>h gives n(b)>0. Bound it above by the minimum of
L and K[1−(Qh+μ)/b]/Q as in THREE_LIVE.

All live nodes have v≥c, all others v>h. Thus the first
transfer at rank one gives, with β=h+(c−h)/L,

    β C(1+H) ≤ K(1−h/c) E,
    E=z−Q[hH+(c−h)W].

Indeed Σ w(v−c)₊≤z/Q−hH−(c−h)W by flow cancellation.
In particular E>0 and c≥h/(1−β C(1+H)/(K E)).
For lower h₀ use h₀H+(c−h₀)₊W as a lower bound for
the subtracted moment because H≥W.

## Recovering a lower mean

Write m=μ/(1−Q), U=(C+dW−K G⁺)₊ and
V=K(1−Q)(z−QcW). By THREE_LIVE (1) and its Jensen ceiling,

    QU ≤ V [1−(Qh+(1−Q)c)/m].

If U>0 then V>QU and m≥[Qh+(1−Q)c]/(1−QU/V).
This lower bound feeds back into d, h and the first score
ceiling. The argument does not divide by an unknown mass
when evaluating interval boxes.

## Four-rank verification method

Compile with clang++ -O3 -std=c++17 -ffp-contract=off
verify_charged.cpp -o /tmp/bcharge and run /tmp/bcharge.
The initial tests are GEOMETRIC_WEIGHT's. After freezing the
lower W and upper (b−μ)n(b), use eight passes of the preceding
bounds, retaining the strongest lower J,H,c,μ,h seen and
the smallest upper score ceiling. In particular the variable
J stores a lower bound for all prefix edges while need stores
one for edges directly from live nodes. Only the latter is
used in the mean test. The check on room uses upper V minus
lower QU. A nonpositive upper denominator excludes the box
when need is positive. The final rejection uses THREE_LIVE (1).
No convergence assumption enters any step.

The checked interval is 11/16 ≤ Q ≤ 23/32. The run prints
PASS 11226189. Combined with GEOMETRIC_WEIGHT this requires
Q>23/32 for four live ranks. A wider experiment ending at
3/4 reached the width guard near (p,Q,b,Δ) =
(0.097149,0.749999,0.074218,0.006196). This is an unresolved
box, not a feasible seller or a counterexample.
