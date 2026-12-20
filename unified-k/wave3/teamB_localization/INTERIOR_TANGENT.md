# Tangent inside the cutoff interval

Use TANGENT_PRICE with D=L_hi≤1. Set v=floor(4D/5) on the
fixed-point grid and f(u)=u/(1+u)^2. For 0≤u≤D,
concavity gives

    (1+v)^3 f(u) ≤ 2v²+(1−v)u.

Write A≥2v²+(1−v)D and take
0≤b≤min(A/24,(1−v)D/P). For T=(t−x₀)₊, the cutoff bound
u≤D−(D/P)(T+x₀−D)₊ gives an upper bound on the scaled
retained contribution of

    AT−bT(T+x₀−D)₊ ≤ [A−b(8+x₀−D)]T+16b.

The last step follows from (T−4)²≥0. The linear coefficient
is at least 16b, so the bound also holds for omitted nodes.
Sum using ΣwT≤J_hi−H−x₀W, where W is the above-cost lower
bound. The coefficient of H is nonpositive. Substitute H≥M
and put E=J_hi−M−x₀W. Thus necessarily

    (1+v)^3 R(1+M) ≤ κ [AE−b((8+x₀−D)E−16M)].

Here R is the cq lower bound on C/Q. The additional test
runs only when the rounded-down saving is positive. A is
rounded up, b down using that same A, and the right bracket
is nonnegative since 24b≤A. The original test is retained.

## Application to 166–172 costs

Use ABOVE_COST with κ=4.060, δ≤.022, n=172 and 165 chord
steps. The two shift allowances are .0605 and .055.
Below 20 use .094, from 20 to 24 use .0575 reduced to
.0565 at r_lo≥.0173. Lower the coarse length floor at 36
to .104. Retain the projected prices of ABOVE_COST with
total errors .06067, .06884, .05498, .04614, .03691 in
order through 36, using .018 on [33,36] under the same
one-sided test. Later rows are unchanged.

Run python3 -B verify_166.py and add --python for the
independent integral implementation. The projected check
covers 534 intervals and 144024 cells, minimum margin
2417327 trillionths. Chord excess is 39729671 trillionths.

The C++ replay passed all nine bands with box counts

    5855 8957 1282725 215357 304169 21751 12271 14753 17599

Hence the inactive case is excluded for this window under
the dependencies of ABOVE_COST. The original tangent alone
hit the depth guard on [29,30], which is inconclusive.

For clarity, the positive-part step uses T≥0, so
T(T+x₀−D)₊ ≥ T²+(x₀−D)T ≥ (8+x₀−D)T−16 even when
T+x₀<D. The baseline for the later projected rows is
ABOVE_COST, including the .086 and .074 length floors at
42 and 48. The tangent uses B=1+κ=5.060. The .065 check
is the legacy linear assertion, not the local integral error.

The Python replay matched the C++ box counts, cell counts and
maximum depths in all nine bands. replay_activation.py 166
reports MATCH with 1883437 boxes and 62030624 cells.
