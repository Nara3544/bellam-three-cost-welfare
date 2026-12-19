# Transfer from any inactive rank

Assume LIVE_BLOCK with l>0, and write L=111/20. For any
1≤j≤l put b=c_j, N=n(b), β=h+(b−h)/L. Then

    β C(1+H)/Q ≤ N Σ w(v−b)₊.                              (1)

Increase q at unit speed at the expense of f_j. The multiplier
of bid profit at price p is 1+ε/F(p) below b and 1 thereafter.
It is nonincreasing, so at each fixed selected reserve the old
winning price or a smaller one wins, including adverse ties.
Thus all retained misses remain admissible. Discarded edges
can still be ignored. The root has zero source because j was
discarded. At nonroots the source in original mass units is

    min(v,b)(K+1−n_v)+(b−v)₊−(v−b)₊ n_child.

The first two terms dominate β(K+1−n_v) since v>h and
0≤K+1−n_v≤L. The child scores are at most N. Apply the radial
identity of INACTIVE_TRANSFER and nonpositivity of the right
derivative of the frozen certificate. This proves (1). Positive
linear combinations also apply to simultaneous transfers. For rates r_j≥0 the
multiplier is 1+ε(Σ_{c_j>p} r_j)/F(p), nonincreasing because
the numerator of the increment decreases and F increases.

For j=l a separate bound is Σ w(v−b)₊ ≤ z(1−b)/(1−μ).
Sum w L_v over v>b. Each incoming edge is live since prefix
children are below b. Its parent is the root or another node
above b. Subtract all outgoing live gains, including discarded
ones, to get Σ_{v>b} w(v−μ)≤z. Use v≤1 and μ≤b.

## Absolute mass consequence

In fact q>69/200. Use j=1 so b=c₁ and N=K(1−h/b).
Let W be the sum of nonroot weights at v>b. The first-level nodes
above b carry total score Σs_i≥(C−Nz)₊ in INACTIVE_MASS
notation. By Cauchy and Σs_i L_i≤CD* (L_i=E(v_i)/F),

    W ≥ (C−Nz)₊²/(LCD*).

Indeed s_i/L_i=w_i n_i≤L w_i. Edge cancellation gives
Σ w(v−b)₊≤z/Q−hH−(b−h)W. Hence

    β C(1+H) ≤ N [z−Q(hH+(b−h)W)].

Run python3 -B verify_block.py (PASS 22519, PASS block 12797).
Coordinates are t,Q,b with ranges as in UNIFORM_REENTRY.
The first test discards boxes with Q>(69/200)exp(t) or
violating INACTIVE_MASS or LIVE_BLOCK. The remaining bounds
on h,H,D* follow INACTIVE_MASS. Use upper N,z,D* and lower C
in the factored W bound. With h₀ a lower bound for h, the
subtracted moment is at least h₀H+(b−h₀)₊W since H≥W.
This permits independent lower bounds for H,W. A negative
upper bracket is impossible by nonnegativity of the true
bracket. In this case the code rejects because the product is
nonpositive and the left side positive. Only for a nonnegative
upper bracket is the product used as an upper bound. All endpoints are rational and
unresolved boxes abort. No assumption on internal holes is used.
