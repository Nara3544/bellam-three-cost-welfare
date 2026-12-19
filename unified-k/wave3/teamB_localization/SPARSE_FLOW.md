# Simultaneous restrictions by rank and live count

Assume LIVE_GAIN's setting. For every 1≤j≤l put b=c_j,
P=F_j/F, B=Σ_{i≤j} f_i(b−c_i)/F_j and A=1−b.
Write r for any integer upper bound on the number of live ranks.
Then with L=111/20,

    [h+(b−h)/L] C(1+H)
      ≤ K(1−h/b) [C−1−(C−1)²/(rC)] (√(A+B)−√B)².

Indeed within each live root subtree sum over nodes above b.
Subtract all outgoing gains of ranks above j from each L_v,
leaving P(v−b+B). All incoming edges to these nodes have
rank above j and all parents except the high root are included.
Thus the weighted residual sum is at most z_i. The LIVE_GAIN
argument now bounds Σw(v−b)₊ by its square-root expression
times (Σz_i/x_i)/P. The first-level x_i are still bounded by
1−c_l≤A. At the selected maximizer for b the denominator
E(v)/F is at most Pv−(P−Q)h, so Q n(b)≤KP(1−h/b).
The factors P cancel in BLOCK_TRANSFER. Finally writing
Δ_i=f_i/F for live i gives

    Σ z_i/x_i = C−1−Σ Δ_i²/(F_i/F) ≤ C−1−(C−1)²/(rC)

by Cauchy. All rank inequalities use the same tree and H.

## Last inactive cost

For j=l we obtain c_l<27/100 for at most three live ranks,
c_l<29/100 for at most five, and c_l<30/100 for at most eight.
In particular for k=8 the middle result applies if l≥2,
and l=1 already gives c_l<1/5 by BYPASS_PRICE.

Two additional finite-count improvements enter the checker.
Pad the live hazards with zeros to length r. AM-GM on 1−a_i
gives Σa_i≤a(t)=r(1−exp(−t/r)). Use z≤a(t)(1−b)
and d≥exp(t)−1−a(t)(1−b)+μ, increasing in t and b.
In INACTIVE_MASS the triangular sum Σ_i s_i Σ_{j≥i}s_j
equals (C²+Σs_i²)/2≥C²(r+1)/(2r). Hence replace D* by

    1−μ+z−C(r+1)/(2rL)−C/(L a(t)).

Run python3 -B verify_sparse.py. After the prerequisite 22519,
the three counts are 375, 217, 169. Use LIVE_GAIN's box tests
with the above replacements, upper a at upper t for z and D*,
upper a at lower t for d0, and lower C in the squared numerator
of the flow deduction. The initial upper b is LIVE_GAIN's bound.
