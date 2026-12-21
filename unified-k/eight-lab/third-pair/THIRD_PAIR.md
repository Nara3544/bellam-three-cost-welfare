# Third pair: strict ordering at all hypothetical 8-cost sub-milestone diagonal minima

All listed coefficients have passed exact certificates. The proof and its post-split assembly were independently cross-audited, including the absorption polynomials, 144 independent exact full-tree replays, and independent replay of the negative cubic coefficient check. Baseline 966b7b1, equal-profit diagonal family only. Coordinates are 0-based. Let b=a0, c=a1, u=a2, v=a3 with 0<v<u≤0.3, other hazards positive, all hazards ≤0.3, A≤403/512, r in [19/1000,15/64]. Let L=b+c, d=r+L, e=r+b, p=bc, U=(1−u)(1−v), S=Σ_{i≥4}a_i. Thus d≤15/64+3/5<1, A<1. Write R=uv(u−v)/(d(d+u)(d+v))>0, T(t)=(d+u+v+1−t)/U.

In the normalized threshold tree (SWAP_ORDER, FIRST_PAIR_WEIGHT), group changed paths by maximal initial sequence of ranks ≥4 (the prefix). Its terminal node z, rank j and weight w are unchanged by the swap; put t=(1−z)∏_{4≤i<j}(1−a_i). Paths skipping both pair elements are unchanged. For each prefix the three completions (→2), (→3), (→3→2) have first-stage weights w1=(u−y)/(d+y), w2=v(1−t)/(d+u+vt), w3=w2 uv t/(d+h), where y=u(1−v)t, h=u(1−vt). Their equivalent positions as virtual lower-tail roots are s1=y, s2=u+(1−u)vt, s3=h. Specifically the rank-3 path heading to either lower rank crosses rank 2 without hitting it, giving virtual remaining gap 1−s2=(1−u)(1−vt).

Let D_t(f)=Σ_i w_i^swap f(s_i^swap)−Σ_i w_i f(s_i). The direct pair gains (u−y)+v(1−t) are invariant, and the difference in the path →3→2 incoming gain is
J(t)=uvt(1−t)(u−v)(d+u+v)/[(d+u+vt)(d+v+ut)]≥0, with J(0)=0.
Also Σ w_i(d+s_i)=(u−y)+v(1−t) exactly. To see it the i=1 term is u−y, the i=2 term is v(1−t)−w2 uvt, and the i=3 term is w2 uvt. Therefore D_t(s)=−d D_t(1). At t=0, D_0(1)=−R. The four-variable exact coefficient check gives D_t(1)≤R T(t).

Correct lower-tail functions. The two lower hazards—called b and c—at virtual position s give direct gains p1=p+b(1−c)s, p2=cs, and along c then b the final edge gain is p3=p(1−s). By the d+prefix+z weight denominator, the total weight H_tail including the virtual root and its outgoing gain G_tail are:
H_tail(s)= e/(e−p−b(1−c)s) + [cs/(d−cs)] e/(e−p+ps),
G_tail(s)=p1+p2+cs*p3/(d−cs).
Exact full-tree replay at 90 rational inputs verifies both decompositions and the prefix flow identity below.

Local lemma for H. Define α=c/d, β=p/(e−p), ell0=b(1−c)/(e−p), h0=e/(e−p). Then H_tail/h0=1/(1−ell0 s)+αs/[(1−αs)(1+βs)]. We have 0<ell0<1, 0<α<1. Also α≥β since α−β = c[(1−b)r+b(1−b−2c)]/[d(e−p)]>0. For β≤d, let F(r,c)=d(e−p)−p at fixed b. It increases in r and is concave in c, so it suffices to check r=19/1000 and c=0 or c=3/10. The former gives (r+b)^2; the latter gives (7/10)b²−(577/10000)b+6061/10^6 with negative discriminant −1364151/10^8. Thus ell∈[−β,α]⊂[−d,1].

Subtract the constant and first-order terms. Using D_t(s)=−dD_t(1), the effective expansion inside D_t is
[1−d(ell0+α)]·1
 + ell0² s²/(1−ell0 s)
 + α (α−β)·s²/[(1−αs)(1+βs)]
 + α²β·s³/[(1−αs)(1+βs)].
All coefficients are nonnegative, and the first is >0 because
1−d(ell0+α)=(1−c)[(1−b)r+b(1−b−2c)]/(e−p).
For k=2,3, use the exact positive average
s^k/[(1−αs)(1+βs)] = ∫₀¹ s^k/[1−(tα−(1−t)β)s]^2 dt.
Both single-pole power-1 (k=2, 0≤pole≤1) and power-2 (k=2, −d≤pole≤1) kernels obey D_t(f)≤−D_0(f)T(t) by exact polynomial certificates. For k=3 in power-2, the weaker certificate D_t(f)≤R T(t)/4 suffices. Also D_0(f)<0: the function f(s)/(s(d+s)) is strictly increasing on s∈(0,.3]. Its log derivative is (k−1)/s−1/(d+s)+j·ell/(1−ell s) for j=1,2. For ell≥0, it is positive by dropping the last term; for −d≤ell<0 it is ≥ d[(1−ds−2s²)]/[s(d+s)(1+ds)]>0. The root formula then gives uv[f(v)/(v(d+v))−f(u)/(u(d+u))]<0. For the first three terms in the effective expansion (call their sum h_low), D_0(h_low)≤−ΦR<0, where Φ=1−d(ell0+α). The cubic term in that expansion has negative root difference, and the local contribution is bounded above by α²β R T(t)/4. Thus after summing over all prefixes, ΔH/h0 ≤ −Φ R(1−S/U) + α²β R (S/U)/4; it suffices to show α²β (S/U)/(4Φ) < 1−S/U.

Local lemma for G. Write G_tail(s)=p+C s−D f(s), using f(s)=s²/(1−αs), C=b+c−p+pc/d and D=(pc/d)(1−α)>0. The full local difference is J(t)+(p−dC)D_t(1)−D D_t(f). Here dC−p>0 because d(b+c−bc)−bc(1−c)>(b+c)(b+c−bc)−bc(1−c)=b²(1−c)+bc+c². The root G difference g0=(dC−p)R−D D_0(f)>0. Using J(t)≥0 and the upper bounds on D_t(1), D_t(f) gives the full local G difference ≥−g0 T(t).

Assemble. The outgoing sum of gains to ranks ≥4 at any nonroot prefix is its normalized node denominator minus d+u+v+1−t (by telescoping the gap products). Multiply by w; each parent's outgoing gain equals its child's weight times denominator. Sum: all internal prefix edges cancel and the remaining root gain to ranks ≥4 is S. Therefore Σ_{nonroot}w T=S/U≤A−L<4/5−L: this follows from u+v ≥ (A−L)(u+v−uv). For H, bound α²β/Φ ≤ c/[(1−c)(1−L−c)] by using d≥c and dropping the nonnegative r term in the denominator. It remains to verify c(4/5−L) < 4(1−c)(1−L−c)(1/5+L). The left side increases in c, the right decreases for 0≤c≤min(L,3/10), 0≤L≤3/5. When L≤3/10 substitute c=L: the difference of right and left has degree-3 Bernstein coefficients (4/5,22/25,339/500,41/100) on [0,3/10]. When L≥3/10 substitute c=3/10: the degree-elevated-to-3 coefficients are (41/100,103/250,33/100,41/250) on [3/10,3/5]. Thus ΔH<0; the G bound follows as ΔG≥g0(1−S/U)>0. Since M remains fixed under exchange of u,v, the welfare odds strictly decrease. At u=v>0 divide by u−v and let u→v. The final negative H upper bound divided by R is uniformly strictly negative at equality because it is bounded by the displayed slack with S/U replaced by A−L; g0/R≥dC−p>0. The ratio R/(u−v)>0 there. Smoothness then excludes equality at an interior minimizer (direction ∂_v−∂_u). Together with known first- and second-pair comparisons this gives a0<a1<a2<a3 for any hypothetical interior minimum below 0.819612.

Scope and dependencies: no global 8-cost lower bound, applies only to equal-profit family and DIAG_STATIONARY §10 compact candidate domain. Does not assume the 8-cost off-diagonal reductions. The tree replays are regressions for the algebra, not the proof of the local kernel inequalities.

Replay files: `third_pair_replay.py` (90 tree comparisons), `third_pair_scalars.py` (exact absorption and pole interval), `third_pair_kernels.py` (positive pole four tests), `third_pair_neg_cubic.py` (2,026,765 positive nonzero coefficients for the negative pole with cubic quarter bound), and the independently coded `negative_square_quad.py` by Sol 6.2 C (3,211,440 positive nonzero coefficients for negative quadratic root-relative bound). Run with Python 3.12/SymPy 1.14.0 and assertions enabled.
