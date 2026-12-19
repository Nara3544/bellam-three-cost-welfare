# Hazard rows after ordering

Assume FULL_ORDER. Use HAZARD_ROWS notation, but set
y_i=Y_i/x, y=y_j, Q=P_{j−1}, b=a_j, α=(1−v)/(xP_j),
l=y−α, g_i=a_i(y_i−(1−v)/(xP_i)) for i≤j,
C=1/(qx), δ=C−1−r−Σ a_i y_i. The parent set is the root
and nodes with incoming rank greater than j, including v=c_j.
Set d_v=K−n(v) off the root and zero at the root, and

    B_v=Σ_{i<j}(a_i Q/P_i)(n_i−g_i p_i),
    p_i=xP_{i−1} n'(t_i(v)),    n_i=n(t_i(v)).

Use ordered extensions as in HAZARD_ROWS. Then

    C(1+H)/(1−b)−yH =
      Σ w [ y d_v + l(n_j+bαp_j) + α B_v ].             (1)

Indeed vary b holding all Y_i fixed, a two-sided motion even
at ties. Above j the normalized price distances scale with
1−b. At nonroot parents the derivative of the denominator is
y, from the term b y in the preceding normalized gain sum.
Edge gains beyond j stay fixed, the j gain has derivative l
and its cutoff velocity is xQα. Lower gains have derivatives
α a_i Q/P_i with cutoff velocities equal to these derivatives
times −xP_{i−1}. The common mean derivative is C/(1−b)−y.
As in HAZARD_ROWS, unfold and differentiate the high equality
at its maximum. All structural zero gaps persist in this motion.

Subtract (1) from the adjoint to obtain

    J_j = C(1+H)/(1−b) + (1−y)H
          + Σ w [(1−y)d_v + (1−l)n_j − α B_v − l(1+bα)p_j].

For nonroot parents write W=Σw, e=Σw l. With U=E(c_j)/(qx)
and t=Σ_{i>j}a_i y_i the suffix flow is exactly e=t−UW:
each denominator is U+l plus outgoing gains for ranks >j.
Cancel internal flows. Root rectangles give
W≥log(1+t/(U+y−y_m)), using the largest cumulative price
decline in that suffix.

In particular set D=U−by, N=K−δ/D, p=(K−QN)/D.
Then n_j≥N and p_j≤p by (14), since the cutoff at high
has normalized denominator D. Also B_v≤(1−Q)n_j.
Use d_v≥−1 off the root and H≥W to obtain

    J_j ≥ C(1+H)/(1−b) + (1−y)N − y p
          + (1−y+Qy)N W − [QN+(1+by)p] e.                (2)

For the first rank after a strict drop, increasing Y_j alone
is feasible in the ordered cone, hence J_j≤0. Thus a positive
right side excludes that split. Uniform positivity is open.

Run Python 3.12 -B verify_order_rows.py. The script compares
the unspecialized row sum with a forward derivative, checks
the exact subtraction and the flow, including every pattern
of ties and strict drops for one rational family with 2 to 8
positive ranks. It makes no assumption of stationarity in
these checks.
Observed PASS 1792 rank identities.
