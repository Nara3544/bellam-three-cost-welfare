# A certified 0.787 welfare lower bound using joint buyer-level coordinates

**Computer-assisted lower bound, independently replayed; not peer-reviewed.** The certificate's 74 classes all verified in outward interval arithmetic. This sharpens the 0.784 general welfare lower bound of [Bellam v2](https://arxiv.org/html/2612.03036v2#S4.SS4) to 0.787. It still leaves a gap to 0.80150. It applies also to the relaxed welfare objective, and does not conflict with the independent relaxed upper witness near 0.80147. The scope is all independent nonnegative costs/values of finite mean, any measurable tie rule.

## 1. Class-dependent reserves

Take m=E[C]>0 (otherwise reserve 0 gives first best), normalize m=1. Write E(r)=∫_0^r F and define the reserve r(s) by E(r(s))=e(s)=1/s−1 for each given level s∈(0,1). This is unique because E is continuous and strictly increasing once positive. We use the levels in the companion rational-weight data. First read x_1=F(r(.8)), and for some classes read x_2=F(r(.55)). The latter is always at least the former by monotonicity. The class data partition x_1 into exhaustive closed intervals (common endpoints harmless), then subdivide x_2 from the class's lower x_1 endpoint to 1 where indicated. Each class specifies a probability mixture at the fixed levels; the checker verifies the partition and that all entries have exact positive or zero mass with sum one. For every active reserve r_i, the class supplies bounds L_i≤F(r_i)≤U_i: use the maximum of all lower bounds whose statistic reserve is at most r_i, and the minimum of all upper bounds whose statistic reserve is at least r_i. Include trivial bounds 0 and 1.

## 2. The joint box

For a tested buyer at value v, set a=1/(1+E(v)); write x=ln a. Fix an interval [a1,a2) of buyer levels, with no reserve level strictly inside. Reserves with level s_i≤a1 contribute at least their weight times a (ordinary seller welfare). Reserves with level s_i=a2 contribute at least their weight times a/s_i (relaxed reserve welfare m+E(r_i)). For active levels s_i>a2, index in decreasing level order so r_i increases. Write e_i=1/s_i−1, and set
 ℓ_i=ln(a(v−r_i)),   z_i=ln(a Π_{r_i}(v)).
These have finite values: a<s_i implies E(v)>E(r_i), hence positive profit permitted. The active reserve's welfare fraction is at least a/s_i+exp(z_i). Overall the lower objective is
 β exp x + ∑_(active i) θ_i exp(z_i),
where β combines exactly all non-profit terms as specified. In a traditional proof one can discard the correlation between a and logarithmic constraints by taking endpoints; here the simplex box and all support planes retain the variable x, making sizable intervals verifiable.

Let g_i=1−a2/s_i>0. We have
 ln a1≤x≤ln a2,   ln g_i≤ℓ_i≤ln(1−a1 e_i/U_i),   ln q_i≤z_i≤0,
where q_i is any positive trial bound with q_i≤1 and q_i(1−ln q_i)≤g_i. Justification: a(v−r_i)≥a(E(v)−e_i)=1−a/s_i≥g_i; and v≤1+E(v)=1/a, while E(r_i)≤r_i U_i, so a(v−r_i)≤1−a1 e_i/U_i. If the right upper endpoint is below g_i the box is empty and no seller/buyer can inhabit it. For z_i, the profit cap on all prices p≥r_i reads F(p)≤min(1, Π_{r_i}(v)/(v−p)) below v. Integrating gives a(E(v)−e_i)≤exp(z_i)(1+ℓ_i−z_i)≤exp(z_i)(1−z_i). The function q↦q(1−ln q) is increasing for q≤1. This proves the stated lower bound using any certified candidate q_i. The checker selects a trial numerically but validates its defining inequality rigorously before using it.

## 3. Valid rows and their exact linear relaxations

Below, Δ=e_{i+1}−e_i>0 where consecutive active reserves occur. Rows (a)–(e) are Bellam's §4.4 profit bounds and his Appendix F sharper link, normalized by a. Row (f) uses the bounded increase in E between two consecutive reserves; row (g) uses the shape statistic's upper bound with the correlated buyer level. The precise claims are all proved by the proof in Appendices below or in the paper.

(a) z_i≤ℓ_i, z_{i+1}≤z_i, and ℓ_i−z_i≤−ln L_i when L_i>0. Price r_i feasible; later reserves have a smaller feasible set.
(b) z_i−ℓ_i≤z_{i+1}−ℓ_{i+1}. This is Bellam's (J5): (aΠ_i)/(a(v−r_i)) is nondecreasing in reserve. For any feasible offer at the earlier reserve, if it remains feasible later dividing by the smaller gap increases its normalized ratio; otherwise its normalized profit is at most F(r_{i+1}).
(c) log(exp(x) Δ+exp(z_{i+1}))≤z_i+ln(1+z_{i+1}−ℓ_{i+1}−z_i+ℓ_i). Bellam's (J2′). On the reserve interval, use F(c)≤Π_i/(v−c) and F(c)≤Π_{i+1}/(v−r_{i+1}); split the integral at their intersection v−Π_i(v−r_{i+1})/Π_{i+1}, which lies between the two reserves by (a),(b).
(d) ln(1−exp(x)/s_i)≤z_i+ln(1+ℓ_i−z_i). This is exactly the integral of the profit cap used in §2.
(e) ℓ_i+ln(1+e_i exp(x−z_i))≤0. Because F(r_i)≤Π_i/(v−r_i), we have r_i≥e_i(v−r_i)/Π_i, and v≤1/a. Here e_i>0 for all our levels.
(f) x+ln(Δ/U_{i+1})≤ℓ_i+ln(1−exp(ℓ_{i+1}−ℓ_i)). Indeed ∫_{r_i}^{r_{i+1}}F≤U_{i+1}(r_{i+1}−r_i), then take logarithms after multiplying by a.
(g) ℓ_i≤ln(1−e_i exp(x)/U_i). Same E(r_i)≤r_i U_i and v≤1/a, retaining x.

Linear rows (a),(b) require no relaxation. For concave ln t on the right use its tangent at any positive rational t_0. For a logsumexp lower bound use any rational mixing slope s∈[0,1] and entropy H(s)=−s ln s−(1−s)ln(1−s), with 0 ln 0 defined as zero. This is the usual supporting-plane inequality ln(e^u+e^v)≥(1−s)u+s v+H(s). Apply to the left of (c) and (e). For the left of (d), ln(1−exp(x)/s_i) is concave in x; for any rational d, subtract d x and take the smaller endpoint value, then add d x. For the right of (f), use, for any d≥0 and t>0,
 ln(1−e^(−t))≤d t−ln(1+d)−d ln(1+1/d),
interpret last term as zero at d=0. This follows by maximizing ln(1−e^(−t))−d t. For the right of (g), similarly fix any d≥0 and maximize ln(1−c e^x)+d x over x<−ln c, where c=e_i/U_i>0. Its supremum is −ln(1+d)−d ln(1+1/d)−d ln c. This gives all matrices as rational coefficients and interval right-hand sides. Support the objective exp terms with rational tangencies. Every exact row is independent of whether the numerical optimizer found close tangent sites.

## 4. Exact check and limiting levels

Let y_j≥0 be arbitrary rational row multipliers. For exact row coefficients A_j and upper enclosed b_j, any feasible point t satisfies c⋅t≥(c+∑_j y_j A_j)⋅t−∑_j y_j b_j; minimize the right linear expression over the known box to obtain a certified lower bound. Implementation computes all logs and exponentials with outward interval arithmetic, bounding each scalar product by the smaller lower endpoint at either interval endpoint. Inputs to the interval checker are exact rational class bounds, weights, partition endpoints, support slopes/tangencies, and multipliers. Numerical SciPy only searches for the latter and does not certify any result.

For 0<a≤.02, every reserve level is at least .1. Bellam's Lemma 3(b) gives pointwise gain fraction at least .8 because τ(y)≥(1−a)/(1−ln y) and y(1−ln y) is increasing for y≤1, while .98/(1−ln .8)>.8 (checked). For a≥.95 every buyer simply has no-trade baseline at least .95, whether or not trade at a chosen reserve also occurs. The proof data cover the remaining intervals precisely. For the limiting case of an a equal to a class boundary or a reserve level, use the interval containing its left endpoint; no profit term is claimed from s_i=a.

On a class, apply the pointwise bound for every buyer value, integrate against probabilities weighted by first-best welfare, and select a deterministic reserve in the finite mixture with at least that welfare. Combining all classes gives the claimed global guarantee. Replay `python bellam_adaptive_joint_replay.py bellam_adaptive_weights_74classes.json 7`, with SciPy and mpmath installed. The trailing worker number is optional; SciPy's role is to regenerate untrusted row multipliers, which are independently checked. 
