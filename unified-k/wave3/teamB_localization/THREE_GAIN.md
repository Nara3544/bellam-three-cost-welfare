# Three live ranks and the cubic correction

Use SPARSE_FLOW with exactly three live ranks. Write b=c_l,
A=1−b, R=(b−μ)/A, and α,β,γ for the three live hazards
in increasing rank order, with sum a. Let G be Σ w L_v
over nodes entered through live ranks. Then

    G ≤ A [a + αβγ/(R+α+β)] ≤ A [a+a²/16].

Indeed retain only live edges and compute a unit-source score
at each node, one plus the sum of outgoing retained gains times
child scores divided by L_v. The root sum with coefficients z_i
is G by unfolding. Below b the score is one. Above b the
denominator in units A is R+(v−b)/A plus all live gains
in those units. Thus FIRST_GLOBAL's gain proof applies to
the live ranks with initial acceptance F and high profit cap FA.
For clarity, a node entered at a rank with preceding hazard
sum p has score at most 1+p by induction, since live gains
in those units sum to at most p(v−b)/A for v≥b.

At a root child i write y=y_i/A. To bound its excess over
one, raise its value to 1−FAy/F_{i−1} and replace preceding
normalized high profits by one. Each gain relative to the
base denominator increases. With coefficients 1+p_previous
the full ratio is [p(1−y)+J]/[R+p+1−y], by LAST-SPLIT §2,
where J is zero for the first two ranks and αβ for the third.
This ratio is at most one since p≤11/10 and J≤p²/4,
so decreasing intensities of coefficients ≥1 cannot increase it.
Multiplying one plus the ratio by y gives at most 1+J/(R+p)
(with zero correction for the first rank). Sum against A times
the hazards and use αβ≤(α+β)²/4 and γ(a−γ)≤a²/4.

All remaining nonroot nodes enter through positive prefix ranks.
Their total weighted denominator is bounded by the sum of
outgoing prefix gains at nonroots, at most
(1−Q)Σw(v−h)≤(1−Q)(z/Q−hH). Thus LIVE_BLOCK gives

    C+dH ≤ K [A(a+a²/16)+(1−Q)(z/Q−hH)].

Consequently t=log C<16/25 for three live ranks. Run
python3 -B verify_three_gain.py (PASS 22519 and PASS three 3 0 1171).
The box is SPARSE_FLOW's three-rank range restricted to t≥16/25
and b≤27/100. The final test uses upper a,z,A, lower Q,h,H
and lower d=d0+μ in the sense that d0 and μ are both lower
bounds. The code also takes the maximum of the d0 bound with
lower C minus one minus upper z. All earlier tests are those
of verify_sparse.py. This does not exclude smaller t.
