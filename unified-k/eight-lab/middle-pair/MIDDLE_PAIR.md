# Strict ordering of an activated pair with exactly two higher hazards

This is a structural reduction inside the equal-profit threshold-tree family. It is not a new lower bound on the welfare guarantee.

Use [LAST-SPLIT](../../continuous/rate/LAST-SPLIT.md) and [UNIFORM](../wave3/teamB_localization/UNIFORM.md) notation. In this proof $i=3$; the common prefix has sorted hazards $0<a_1\le a_2\le a_3\le3/10$, followed by four hazards $(u,v,w,z)$; assume $0<u,v,w,z\le3/10$, $u>v$, $v\le w$, $19/1000\le r\le15/64$, and total hazard sum $A\le403/512$. The normalized comparison parameters are $A=\sum_j a_j$, $q=\prod_j(1-a_j)$ (both over the whole vector), $d=(1+r)(1/q-1)-A$, $0<K\le91/20$, $D=d/K\le r$. Let $n=n_i$ from LAST-SPLIT (2), $e=r+p_i$, and $F_K=(1+r)/q-K S_K$, where $S_K=G-DH$. Swapping $u,v$ preserves all these scalars and the prefix function $n$.

**Claim.** The swap increases $S_K$ strictly. This continues to prohibit equality $u=v$ at an interior minimum provided $v<w$ there. Thus, once the penultimate order $a_4<a_5$ is established, the middle pair of an 8-cost sub-milestone interior minimizing diagonal is strictly ordered $a_3<a_4$ (zero-based hazard indices). All claims concern an activated comparison at the above cap, as in the last and penultimate pair proofs.

## 1. Comparison formula

Put
$$
\begin{gathered}
t=1-w,\quad E=e+u+v+w,\quad s=1-(1-u)(1-v)t,\\
z_a=a(1-b),\quad y_a=a(1-b)t,\quad J_a=a+(1-a)b t,\quad x_a=a(1-bt),\\
C_a=\frac{b w\,ab\,t}{e+a+bt},\qquad (a,b)\in\{(u,v),(v,u)\},\\
M_a=(a-y_a)n(y_a)+b w\,n(J_a)+C_a[1+n(x_a)-n(J_a)].
\end{gathered}
$$
Here the subscripts on $z_a$ distinguish these two coordinates from the given top hazard $z$. The terms of LAST-SPLIT (5) that can change are $u n(0)+v n(u)+w n_{i+2}(0)+z n_{i+2}(w)$. The penultimate-pair calculation gives
$$
n_{i+2}(0)=n(u+v-uv)+\frac{uv[1+n(z_u)-n(u+v-uv)]}{e+u+v}.
$$
Applying (2) instead at input $w$, the earlier prefix's child contribution is $(e+s)n(s)-(e+s)+D$: those earlier gains and arguments are exactly the ones from input $s$ of $n$. The two additional child edges have gains $u-y_u$ and $v w$. The former invokes $n(y_u)$ directly. The latter invokes $n_{i+1}(vt)$, whose earlier prefix's arguments are those of $n(J_u)$ and whose extra edge has gain $uvt$ and child argument $x_u$. Its normalized denominator is $e+u+vt=e+J_u+uvt$, giving
$$
n_{i+1}(vt)=n(J_u)+\frac{uvt[1+n(x_u)-n(J_u)]}{e+u+vt}.
$$
Therefore $E n_{i+2}(w)=E-D+(e+s)n(s)-(e+s)+D+M_u$. These rational formulas are valid even for extended inputs such as $s$; the symmetric terms cancel. Writing $m(a)=(n(a)-n(0))/a$, $\mathcal F=m(v)-m(u)$, and $\Delta S=S_{K,\mathrm{swap}}-S_K$, we have
$$
\frac{\Delta S}{uv}=
\mathcal F - \frac{w[n(z_u)-n(z_v)]}{e+u+v}
-\frac{z(M_u-M_v)}{uvE}. \tag{1}
$$

## 2. Positive derivative and decreasing curvature throughout the needed interval

We require $n'>0$ and $-n''>0$ decreasing on $[0,J_u]$. Note $J_u\ge u$ and $J_u-J_v=(u-v)w>0$. Also $J_u=u+(1-u)v(1-w)\le u+(1-u)v(1-v)\le447/1000$, since $w\ge v$ and $u,v\le3/10$. Consider the auxiliary physical diagonal with the original common prefix followed by $J_u$ and an extra final hazard. Without the extra hazard its normalized $d$ is at most the value for the prefix followed by $u+v-uv$, since $d$ increases with any appended hazard. Combining consecutive $u,v$ into $u+v-uv$ preserves their product of complements and reduces the hazard sum by $uv$; hence it increases $d$ by $uv$. In the original vector, appending $w$ to the prefix followed by $u,v$ increases $d$ by
$$
w\left(\frac{1+r}{q_{uv}(1-w)}-1\right)>wu\ge uv
$$
where $q_{uv}$ is the product of complements through $u,v$, and $1/q_{uv}-1\ge u$. Appending $z$ increases it further. Thus one auxiliary extra hazard, chosen in $(0,1)$ by continuous strict increase to infinity, makes its $d$ exactly the original $d$. This preserves $K,r,D$ and $n$. The appended $J_u$ is the step ending at $c_{i+1}=U_{i+2}=U_m$ of the auxiliary model ($m=i+2$), so the endpoint is covered by UNIFORM. The positive left derivative there and the ENDPOINT proof imply $n'>0$ throughout this step, including the corresponding one-sided derivatives at its endpoints.

For completeness the normalized relation $Qn=Q-D+\sum_j g_j n_{j-1}(s_j)$ has $Q=e+s$, $s_j=(1-s)h_j$, $g_j=a_j-s_j$, and constant $h_j=a_jP_i/P_j>0$. Every child evaluation remains in the earlier physical step $0\le s_j\le a_j$. By induction over those steps, $(Qn)''=\sum_j h_j^2[-2n_{j-1}'+g_jn_{j-1}'']\le0$, giving $h(s):=(e+s)^2 n'(s)>0$ nonincreasing since $h'=Q(Qn)''$. We also require $k(s):=-n''(s)$ nonincreasing. The inequality is equivalent to $n'''\ge0$ on $[0,J_u]$. It is proved by the exact dyadic interval coverage below and the analytic [tiny-prefix gate](TINY_PREFIX_GATE.md); the proof does not use floating-point sampling.

## 3. Two comparisons valid for every such $n$

For decreasing $h>0$, compare the weighted-slope integral for $\mathcal F$ with the integral on $[b,a]$, where $a=u(1-v)\rho$, $b=v(1-u)\rho$, $0<\rho\le1$. The base measure is $(e+s)^{-2}\,ds$. The weights for $\mathcal F$ are $(u-v)/(uv)$ on $[0,v]$ and $-1/u$ on $[v,u]$; an interval penalty has a nonnegative constant weight on $[b,a]$. The cumulative signed integral starts at zero, and its only possible minima are at $u$ and (if $a<v$) at $a$. Consequently a multiple of the interval integral is at most $\mathcal F$ whenever the proposed (nonnegative) coefficient does not exceed both ratios of the unsigned unpenalized to unweighted-interval integrals at those points. This follows by integration by parts against $h$, exactly as in the penultimate-pair proof. Those ratios are
$$
R_{\mathrm{end}}=\frac{(e+a)(e+b)}{\rho\,e(e+u)(e+v)},\qquad
R_{\mathrm{int}}=\frac{a(e+b)}{\rho uv e}\quad(a<v).
$$
For $\rho=1$, both are at least $1/(e+u+v)$: for the first use $(e+u+v)(e+a)(e+b)-e(e+u)(e+v)\ge0$ because
$$
(e+u+v)[e^2+e(u+v-2uv)+uv(1-u)(1-v)]-e[e^2+e(u+v)+uv]
$$
has $e^2$ coefficient $u+v-2uv>0$, $e$ coefficient $(u+v)(u+v-2uv)+uv[(1-u)(1-v)-1]\ge 0$, and nonnegative constant term. For the $e$ coefficient, with $U=u+v$ and $V=uv$, it equals $U^2-3UV+V^2\ge U^2(1-3U/4)>0$ since $V\le U^2/4$, $U\le.6$. The interior ratio times $(e+u+v)$ is at least $(u+v)(1-v)/v\ge2(1-v)>1$. For general $\rho$, both ratios are at least $\rho(1-u)(1-v)/e$: for the endpoint use $(e+a)/(e+u)\ge\rho(1-v)$ and $(e+b)/(e+v)\ge\rho(1-u)$; for the interior use $R_{\mathrm{int}}\ge(1-v)/v\ge(1-v)/e$ if $e\ge v$. More generally, without this restriction, $R_{\mathrm{int}}=(1-v)(e+\rho v(1-u))/(v e)\ge\rho(1-v)(1-u)/e$ directly. In (1) we may therefore bound the first-high penalty by $w\mathcal F$, and the contribution with coefficient $zt/E$ and interval $[y_v,y_u]$ by
$$
\frac{z e}{E(1-u)(1-v)}\mathcal F. \tag{2}
$$
In particular these comparisons require no hypotheses on curvature beyond weighted-slope monotonicity.

The other basic identity is
$$
\mathcal F=(u-v)\int_0^1 \int_0^1 s\, k\bigl(s[v+\theta(u-v)]\bigr)\,ds\,d\theta. \tag{3}
$$
If $X(s,\theta)\ge \lambda s[v+\theta(u-v)]$, $0<\lambda\le1$, nonincreasing $k$ and the substitution $t'=\lambda s$ give
$$
(u-v)\int_0^1\!\int_0^1 s\,k(X(s,\theta))\,ds\,d\theta
\le\lambda^{-2}\mathcal F. \tag{4}
$$
Three uses of (4) are given below. All coordinates lie in $[0,J_u]$.

## 4. The second-high penalty

Write $A_{\ell,h}=(n(h)-n(\ell))/(h-\ell)$. The part of $M_u-M_v$ outside the chain is
$$
uvt[n(y_u)-n(y_v)]+uv w\{A_{y_v,J_u}-A_{y_u,J_v}\}. \tag{5}
$$
Here $J_u=y_v+u$ and $J_v=y_u+v$. The first term in (5) is already covered by (2). For the secant difference, use $y_u-y_v=(u-v)t$; the two uniform arguments are $y_v+s u$ and $y_u+s v$. For $s\ge t$ the contribution is nonpositive and may be dropped. Changing variable $s\mapsto t(1-s)$ on the remaining integral gives exactly an upper bound
$$
(u-v)t^2\!\int_0^1\!\!\int_0^1 s\,k\bigl((1-\theta)[y_v+t(1-s)u]+\theta[y_u+t(1-s)v]\bigr)\,ds\,d\theta.
$$
The argument of $k$ is at least $(1-u)t[v+\theta(u-v)]$ because $y_v=v(1-u)t$ and $y_u=u(1-v)t$. In particular it is at least $(1-u)t\,s[v+\theta(u-v)]$. By (4) the secant difference is at most $(1-u)^{-2}\mathcal F$. Its contribution to the penalty in (1) is thus at most
$$
\frac{zw}{E(1-u)^2}\,\mathcal F. \tag{6}
$$

For the chain let $A_a=A_{x_a,J_a}$, with $J_u-x_u=vt$ and $J_v-x_v=ut$. Since
$$
\frac{C_v}{C_u}=\frac{u}{v}\frac{e+u+vt}{e+v+ut}\ge\frac{u}{v},
$$
one has
$$
C_u(1-vtA_u)-C_v(1-utA_v)\le C_u vt(A_v-A_u), \tag{7}
$$
provided $(u+v)tA_v\le1$. In fact subtraction of the right side gives $(C_v-C_u)(utA_v-1) + C_u(u-v)tA_v$. This is nonpositive by $C_v-C_u\ge C_u(u-v)/v$ and $1-utA_v\ge vtA_v$. To verify the provision, use the induction bounds $Qn\ge Q-D$ and $(Qn)'\le1+p_i$ from LAST-SPLIT (2)–(3) and positive child slopes. They give
$$
A_v\le\frac{1+p_i-n(x_v)}{e+J_v}\le\frac{p_i+D/(e+x_v)}{e+J_v}.
$$
For $e\le1$, use $D\le r$, $e=p_i+r$, and $p_i+D/(e+x_v)\le p_i+r/e\le1$. Also $(u+v)t\le e+J_v$, which holds if $e\ge uv$: indeed $(u+v)t-J_v=-vw+uvt\le uv$. To see $e\ge uv$, let $V=uv$. The original three hazards $u,v,w$ with $w\ge v$ give
$$
d\ge u^2+v^2+w^2+uv+uw+vw\ge u^2+3v^2+2uv > \tfrac{91}{20}uv .
$$
The first inequality expands $1/q$ through total degree two, with nonnegative remainder; the final one uses $u^2+3v^2\ge 2\sqrt3\,uv$. Activation $d\le Kr$ then gives $e\ge r>uv$. For $e\ge1$, simply use $A_v\le(1+p_i)/(e+J_v)$; the original sum bound $A\le403/512<4/5$ implies $(u+v)(1+p_i)\le(4/5-p_i)(1+p_i)\le4/5<e$. These arguments establish (7) throughout the required domain.

To bound $A_v-A_u$, the uniform arguments $x_v+s ut$ and $x_u+s vt$ are separated by $(u-v)(1-st)$, since $x_u-x_v=u-v$. Apply the substitution $s=1-b$; the separation becomes $(u-v)(1-t+bt)$. Both endpoints are now at least $(1-ut)[v+\theta(u-v)]$ after linear interpolation between $x_v$ and $x_u$, since $x_v=v(1-ut)$ and $x_u=u(1-vt)$. A constant-weight component can be bounded without loss using the same observation: because $k$ decreases,
$$
\begin{aligned}
A_v-A_u
&\le (u-v)\int_0^1\!\int_0^1 [(1-t)+bt]\, k\bigl((1-ut)[v+\theta(u-v)]\bigr)\,db\,d\theta\\
&=(2-t)(u-v)\int_0^1\!\int_0^1 b\, k\bigl((1-ut)[v+\theta(u-v)]\bigr)\,db\,d\theta\\
&\le\frac{2-t}{(1-ut)^2}\mathcal F .
\end{aligned}
$$
Multiply by $z C_u vt/(uvE)$ in (7). As $C_u/(uv)=vwt/(e+u+vt)$ and $vt/(e+u+vt)\le1/2$ for $u>v$, this contribution is at most
$$
\frac{50 z v w}{49E}\,\mathcal F ,
$$
using $t(2-t)\le1$ and $1-ut\ge7/10$.

Collect (2), (6) and (7). Their combined leakage is at most
$$
\frac{100z}{49E}\left(e+w+\frac{vw}{2}\right)\mathcal F\le \frac{100z}{49}\,\mathcal F,
$$
because $vw/2\le u+v$. With the first-high leakage included, (1) is bounded below by
$$
\frac{\Delta S}{uv}\ge\left(1-w-\frac{100z}{49}\right)\mathcal F\ \ge\ \frac{43}{490}\mathcal F>0.
$$
Strictness at equality follows by (3) after dividing by $u-v$, with continuous positive curvature at fixed $D$, and by comparing opposite permutations of $(a+\varepsilon,a-\varepsilon)$. From $h>0$ and $(Qn)''\le0$ we have $k=-n''>0$ even if the curvature certificate is merely weak. The extra hypotheses used only here, namely original $A\le403/512$ and the curvature certificate's sorted three-hazard prefix and $19/1000\le r\le15/64$, are available for a hypothetical interior sub-milestone 8-cost minimizer via DIAG_STATIONARY and the earlier three pair proofs. At such a minimum strict activation is guaranteed; $v<w$ is provided by the penultimate argument and persists in the equality-direction limit. The comparison is at the same $K$ throughout each swap; at equality $A,q$ have zero first derivative, so $D$ has zero first derivative as required for the directional conclusion.


## 5. Exact curvature verification

Use prefix coordinates \((a_1,a_2,a_3)\), evaluation coordinate \(s\in[0,447/1000]\), and \(r\) as above. Add the necessary restrictions \(p_i+s\le403/512\) and \(D\in[d_s/(91/20),r]\), where
\[
d_s=(1+r)\left(\frac{1}{P_i(1-s)}-1\right)-p_i-s .
\]
These follow from the monotonicity of \(d\) under appending a hazard: in Section 2, append \(s\le J_u\) rather than \(J_u\) and keep no extra hazard. All required \(n'''\) evaluations are in this enlarged domain. Boundary zero hazards are allowed in the checker because all denominators remain positive; they pose no extra hypothesis.

For a rational coordinate box, let \(B_j=(r+p_i+s)^j n_i^{(j)}(s)/j!\). Write \(n_i(s+(r+p_i+s)\eta)\) as \(1-D/[(r+p_i+s)(1+\eta)]\) plus each child contribution. A child at \(h(1-s)\) has perturbed normalized input \(-\ell\eta\), where \(\ell=(r+p_i+s)h/(r+p_{\rm child}+h(1-s))\). Its gain is \(g+h(r+p_i+s)\eta\), where \(g=a_j[1-\text{survival}\cdot(1-s)]\); use this factored formula when enclosing the interval. Multiply the known child polynomial by \(g/(r+p_i+s)+h\eta\), then divide by \(1+\eta\) in truncated degree-three Taylor arithmetic. Finally add the exact standalone \(1-D/[(r+p_i+s)(1+\eta)]\) contribution, without subtracting two interval copies of 1. This computes \(B_3\) exactly at a point and encloses it on an interval.

The interval checker uses integer outward rounding on a dyadic grid \(2^{-44}\). Its other exact domain predicates are:
- Tighten lower ordering bounds, upper ordering bounds, and upper bounds forced by the sum constraint. The discarded points cannot satisfy the original constraints.
- At lower hazard endpoints, use \(d_s\) monotonicity in every hazard and in \(r\) to get a constant dyadic lower bound for \(D\). The activation discard minimizes a linear lower bound on \(d_s-(91/20)r\) by checking the two \(r\) endpoints. The upper bound for \(D\) is the upper \(r\) endpoint.
- Since \(B_3\) is affine in \(D\), certify it at both constant \(D\) endpoints on the current box. If both are nonnegative, the whole \(D\) range is nonnegative.
- If all three hazards and \(s\) are at most \(1/1000\), use the tiny-prefix analytic gate instead of literal interval evaluation.
- Otherwise subdivide. No unresolved leaf, failed arithmetic, or incomplete computation is accepted.

Run `python3 -B middle_curvature.py` and independently `g++ -std=c++17 -O3 middle_curvature.cpp -o middle_curvature && ./middle_curvature`. The exact successful coverage closes 26,670 internal subdivisions (maximum depth 47): 9 domain exclusions, 1,492 activation exclusions, 512 analytic tiny-prefix leaves, and 24,658 confirmed nonnegative interval leaves. The C++ replay uses signed 128-bit intermediates and checks every narrowing to signed 64-bit. Its floating-point values appear only in the diagnostic for an unresolved box and do not authorize success. `verify_middle_pair_order.py` independently ran 160 fixed-\(K\) cases (32 near ties) and 75 exact own-odds cases; these replays check the algebra and are not the interval proof.
