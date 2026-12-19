# An absolute zero-cost mass bound with arbitrary live suffix

In LIVE_BLOCK's setting suppose l>0. Then

    q>1/3,     Q=q/F>9/20.

Write c=c₁, h=M/(qK)=d/(QK), L=1+91/20, t=log C.
All positive selected values v exceed h and h<c. Thus
E(h)/F=Qh. Since E/F has slopes at most C, the exact sum in
LIVE_BLOCK and edge cancellation give

    C/K = Σ w(L_v−Qh) ≤ C Σ w(v−h) ≤ C(z/Q−hH).

In particular dH≤Kz−Q. Also the first-mass motion of
INACTIVE_TRANSFER has, at each nonroot, source at least

    h(K+1−n_v)−K(1−h/c)(v−h).

Indeed the first child has score at most K(1−h/c), and
(v−c)₊≤v−h. Its motion contributes nonnegatively. Summing via
radial stationarity, using the zero root source, gives

    h C(1+H) ≤ (1−h/c)(Kz−dH).                               (1)

## A lower bound on the first-level weighted score

For a live rank i put a_i=f_i/F_i, y_i=F_i(1−c_i)/F,
z_i=a_i y_i, p_i=Σ_{l<j<i}z_j, and s_i=z_i n(θ_i(1)).
Thus Σs_i=C, s_i≤L z_i, Σa_i≤t. At the selected child v_i,

    L_{v_i} ≤ 1−μ+p_i−y_i.

In fact v_i≤θ_i(1)<c_i, and the cutoff is at least c_l.
At the cutoff a bid missing i must match at least F y_i
in profit. With acceptance at most F_{i−1} and price at
least the cutoff, this implies F_{i−1}(1−θ_i(1))≥F y_i.
Expand E at the cutoff, replacing the positive parts for
ranks l<j<i below which the cutoff lies with care: if some
such cost exceeds the cutoff the expansion with signed gains
would underestimate E. Instead let r<i be the largest rank
at or below the winning missed bid price P. Then
E(θ_i(1))≤E(P), and E(P)/F=1−μ+Σ_{l<j≤r} z_j−F_r(1−P)/F,
which proves the bound also across holes.

Now Σs_i y_i≥C²/(Lt) by Cauchy since Σs_i/y_i≤Lt.
Also Σs_i(z−p_i)≥Σ_i s_i Σ_{j≥i}s_j/L≥C²/(2L).
So Σs_i L_{v_i}≤C D*, where

    D*=1−μ+z−C/(2L)−C/(Lt)>0.

Cauchy gives Σ_first w n_v=Σs_i/L_{v_i}≥C/D*. In particular

    H ≥ (C/Q+C/D*)/(L−C/Q).                                 (2)

## Exact exclusion

Suppose either conclusion fails. Then Q≤min(1,max(9/20,C/3)).
Since C/Q<L we have 0<t<2. Run python3 -B verify_inactive_mass.py:
PASS 22519. On the (t,c) rectangle use C=exp(t) with degree
12 lower bound and geometric tail upper bound (t≤2). Bound
z≤t(1−c), μ≥(1−Q)c and d≥exp(t)−1−t+tc+(1−Q)c,
using monotonicity of exp(t)−1−t. With Q bounded above and
C below this gives h below, D* above and H below by (2).
Replace K by 91/20 on the right of the two necessary tests
and in the denominator of h. The right side of (1) uses
nonnegative factors after the dH test. A surviving box at
the subdivision limit aborts. No tree size enters this check.
