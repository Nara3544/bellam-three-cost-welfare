# Nine-cost stationary separation of the two highest hazards

At a global minimum of the true one-zero-cost **nine-cost diagonal** staircase family, put \(u=a_7,v=a_8\) (one-based). Then
\[
                       \frac1{140}u^2<v-u<\frac52u^2 .
\]
This is a necessary stationary-candidate gate, not a new value or unrestricted seller reduction, and not a claim for nonstationary diagonals. Strict positivity alone already follows from strict hazard ordering; the quantitative lower bound is proved below.

## Inputs and scalar cover

Write \(A=\sum a_j,\ p=A-u-v,\ e=r+p,\ Q_e=e+u,\ K=44814591370690667/10^{16}\). [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) ensures interior attainment and strict activation, so at own odds \(\kappa<K\), the frozen raw coefficient parameter is \(D=d/\kappa<r\). The [unrestricted continuous bound](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/global/README.md) implies the loose \(\kappa>4\). Use the [ordered candidate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/effdbccd7b8d0dafa39746ad0fa9db693990e5d7/unified-k/nine-lab/ordered-candidate/README.md) and [first stationary moment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/6ad45c6e3a1de5afcff76f1ed47303bb2372ab78/unified-k/nine-lab/first-stationary-moment/NINE_FIRST_STATIONARY_MOMENT.md): \(A\in[9/25,79/100]\), \(r\in[1/50,113/500]\), \(r\ge3A^2/20\), all eight hazards in \((A/50,3/10)\), sorted, and \(S_2-A^2/8\le\min(13/200,A^2/4)\). Thus \(v\ge A/8\), \(p\le6u\), \(p\ge3A/25\). The ordinary four-scalar gain/weight bound of the ordered-domain proof applies, with
\[
 S_2\ge \max\{A^2/8,u^2+v^2+p^2/6\},\quad
 1/q\ge[(1-u)(1-v)(1-p/6)^6]^{-1}
\]
and trapezoid gain factor \(3/7=(8-2)/(2(8-1))\) multiplying the integral. The clearance mask replaces \(G\) by its upper bound **first** in \(C+dH_{\rm root}+d(G-A)/(r+A)-KG\), using \(d/(r+A)<K\). Only then do the lower bounds for \(C,d,H_{\rm root}\) and other nonnegative factors enter.

## Transfer of the highest-pair upper proof

Use the [exact stationary identity](https://github.com/Nara3544/bellam-three-cost-welfare/blob/15ee93b30b3fdd71c327c37f07a12fffdb94c728/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP_IDENTITY.md), which works at any finite prefix count, in the physical step of the common six lower hazards. Write \(n(t)\) for their raw coefficient and \(S=n'(u)>0\). Set \(E=[n(u)-n(0)-u n'(u)]/u^2\). The exact necessary equality is
\[
 v-u=u^2 E/W,\qquad W=S+[n(u)+H/\kappa]/(1-u).
\]
This is the derivative at **frozen actual** \(\kappa\), not stationarity of the cap residual. The lower bound \(W\ge S+W_0\) follows from \(D\le r\), where \(W_0=[(p+u)/Q_e+H_{\rm root,lo}/K]/(1-u)\). Also \(S\le(p+\bar D/Q_e)/Q_e=:Y\), by the upper raw-score derivative; here \(\bar D=\min(r,\{(1+r)([(1-u)(1-v)(1-p)]^{-1}-1)-A\}/4)\) is an upper bound from the prefix survival product and \(\kappa>4\).

Write \(J(t)=(e+t)n(t)\). As in [the published upper separation calculation](https://github.com/Nara3544/bellam-three-cost-welfare/blob/15ee93b30b3fdd71c327c37f07a12fffdb94c728/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP.md), the positive physical slopes and concavity give
\[
 E=\frac{S}{e}+\frac1{eu^2}\int_0^u t[-J''(t)]\,dt,\quad
 \frac EW\le\frac1e\max\left\{\frac M{2W_0},\frac{Y+M/2}{Y+W_0}\right\}
\]
whenever \(M\ge-J''(t)\) for that prefix and evaluation interval. The bound partitions the earlier prefix sum \(z\in[0,p]\) and selected hazard \(\alpha\in[0,u]\) each into four equal intervals. Any recursive child in the six-rank prefix has evaluation at most its physical step length, hence at most \(u\). With \(h\in[\alpha (1-p+z+\alpha)^+,\alpha]\), the child argument \(s=h(1-t)\), gain \(g=\alpha-s\), and denominator \(Q_c=r+z+s\) give bounds \(n'_c\le J^+\), \(g/Q_c\le g^+\) exactly as in the pinned upper proof. For the pointwise \(J^+\) bound use the smaller of \(1+1/r\) and \((z_{\rm hi}+\bar D/Q_{c,\rm lo})/Q_{c,\rm lo}\). The uniform recurrence in the proof gives \(M=p b^+/(1-p\mu)\), with \(b^+=\max 2\alpha^+ J^+(1+g^+)\) and \(\mu=\max\alpha^+g^+\); neither formula uses the number of child ranks. Division is used only when the denominator is strictly positive over the interval. Uncertain leaves split.

The exact box can pass either because its actual quadratic separation is already on the desired side, because the upper bound on \(E/W\) is strictly below the selected bound \(5/2\) (or 3 in the quicker weaker replay), or because its gap violates the necessary stationarity identity. The scalar cover uses no lower bound on \(S\) beyond the positive physical UNIFORM slope, so the earlier specialized slope-debit lower certificate is not inherited or needed.

## Quantitative lower separation and count-free endpoint slope

The [published UNIFORM endpoint proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md) bounds the negative normalized debit in its formula (2) above by one. A new exact replay of the same three-variable **diagonal** debit, with threshold \(19/20\), gives \(Q_e^2 n'(u)>D/20\) at every nontrivial physical left endpoint of any finite active staircase with \(0<\kappa\le91/20\). The first no-child endpoint has \(Q_e^2 n'=D\) exactly. For the original value derivative let \(P_i\) be prefix survival and write \(E/q=xQ_e\), \(d_{\rm base}=M/q=x d\), and \(dv_{\mathrm{value}}/dt=xP_i\). The unnormalized endpoint statement \(P_i(xQ_e)^2 n_{\rm raw}'\ge x d(1-\mathrm{debit})\) therefore gives \(Q_e^2 n'(t)\ge(d/\kappa)(1-\mathrm{debit})\), since \(n=n_{\rm raw}/\kappa\). This checker does not strengthen the slightly off-diagonal UNIFORM variant. Together with the existing monotone weighted slope, it also gives \((e+t)^2n'(t)>D/20\) over each corresponding lower physical interval, not just its endpoint.

Use the monotonicity of \(S/(S+c)\) for \(c>0\) and \(E\ge S/e\), where \(S=n'(u)\). Put \(X=\delta_\ell/(20K Q_e^2)\) using the ordinary lower \(d\) bound \(\delta_\ell\). The stationary ratio obeys
\[
 \frac{v-u}{u^2}\ge
 \frac{X}{e\{X+[n^++H^+/4]/(1-u)\}}.
\]
The prefix sum is \(p\) over six ranks. By LAST-SPLIT, \(n^+\) is the smaller of \(1+p\) and \(1-\delta_\ell/(KQ_e)+[pu+(p^2-p^2/6)/2]/Q_e\). An upper \(H^+\) follows either from \(G_{\rm hi}/r\), or by summing the exact two upper root contributions and a prefix root bound, plus \((G_{\rm hi}-A)/r\) for deeper nodes. For the prefix root bound use the trapezoid upper of \(\int_0^p (r+t)^{-1}\,dt\) plus the endpoint surplus \(u[1/r-1/(r+p)]\), or the independent \(p/r\) cap, whichever is smaller. The surplus holds by monotonicity of this decreasing integrand on each prefix interval of width at most \(u\), so cumulative endpoint differences telescope. The directed tester cross-multiplies positive terms, or reads the direct lower separation from the box. No unrelated eight-cost lower debit or sampled curvature estimate enters.

The exact Fraction quantitative endpoint replay `verify_uniform_quantitative_slope.py` uses 26659 total binary partition nodes and positive rational components only; it uses the same analytic outside masks and directed endpoint orientations as UNIFORM. The lower gap executable `verify_nine_top_gap_lower.cpp` covers 8120 shape, 4005 activation/residual, 2357 direct target and 20088 lower derivative leaves, with 34569 closed splits and maximum split-node depth 34.

## Replay

Build `verify_nine_top_gap_sharp.cpp` as C++17 with signed 128-bit intermediate support, then run the resulting program. The primary \(5/2\) proof has exact leaves (shape, activation/residual, direct target, derivative target/exclusion) \(229,1880590,199773,1039208\), on \(3119799\) closed binary splits, maximum split-node depth \(54\). The quicker but weaker factor-3 replay `verify_nine_top_gap.cpp` has leaves \(168,35161,4807,30191\), \(70326\) splits, depth \(32\). Their decision logic is identical except for the target constant and non-success diagnostics. A strict failed interval, unresolved contraction or incomplete coverage cannot silently count as a pass. The resulting top separation may be intersected with another stationary exclusion or contraction, but no new global exterior is certified by this gate alone.
