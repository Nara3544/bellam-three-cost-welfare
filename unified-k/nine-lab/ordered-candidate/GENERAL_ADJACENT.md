# Adjacent-pair ordering: arbitrarily many higher hazards cost one bounded loss

**Claim.** This is a structural conditional theorem in the true equal-profit threshold-tree family. Fix any finite hazard vector with a lower prefix of length \(i\), the compared adjacent hazards \(u>v>0\) and one or more higher hazards \(b_1,\dots,b_j\); let \(S=\sum_\ell b_\ell\). Assume \(u,v\le3/10\), total \(A\le79/100\), \(r>0\), and a comparison at \(0<K\le91/20\) with \(D=d/K\le r\). Suppose one of the higher hazards is at least \(v\). Write \(e=r+p_i\), \(B=u+(1-u)v\), and \(n=n_i\) for the normalized raw lower-prefix function at this frozen \(D,r\) in [LAST-SPLIT (2)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md). Assume \(n'''(t)\ge0\) for \(0\le t\le B\). Then exchanging the inverted adjacent hazards strictly **increases** the normalized comparison score \(G-DH\) and lowers the residual \(F_K=(1+r)/q-K(G-DH)\). At the old own odds this also strictly improves the ratio. In particular, there is no dependence of this upper-tail argument on the number of higher hazards.

At an interior tie \(u=v>0\), the same argument excludes this tie from a minimizing diagonal if a higher hazard is strictly larger and the hypotheses hold in the one-sided comparison limit. Below we specify which auxiliary derivative domains must hold. This theorem neither states them for arbitrary lower prefixes nor proves a global lower bound.

## 1. Available slopes and auxiliary domain

We will use \(n'>0\), \((e+t)^2n'(t)>0\) nonincreasing, and \(k=-n''>0\) nonincreasing on \([0,B]\). The last monotonicity is precisely the assumed third derivative. The others follow from the [checked UNIFORM slopes](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md) on a two-higher physical auxiliary vector: use the original lower prefix, followed by \(B\), then an extra filler hazard making \(d\) exactly the original \(d\). Such a filler exists. Combining \(u,v\) into \(B\) preserves their survival and raises \(d\) by \(uv\). Appending any original higher hazard \(h\ge v\) to the old pair lands at
\[
 d_{\rm pair}+h\Big(\frac{1+r}{q_{\rm pair}(1-h)}-1\Big)>d_{\rm pair}+hu\ge d_{\rm pair}+uv.
\]
The increment is monotone when appending again and does not depend on the order of those higher hazards. Therefore the fused vector without the filler has smaller \(d\). Strictly increasing the filler makes \(d\) range continuously to infinity. The auxiliary step by \(B\) ends at the last cutoff covered by UNIFORM; at the old \(K,r,D\) the auxiliary vector is activated. For any \(s\le B\), \(d(\mathrm{prefix},s)\le d(\mathrm{prefix},B)<d_{\rm original}\) by monotonicity. Thus any separate \(n'''\) certificate using the premise \(D\ge d(\mathrm{prefix},s)/K_{\rm cap}\), for \(K_{\rm cap}\ge K\), can be invoked on this step.

Write \(e+t=Q_t\). The endpoint argument uses \((Q_t n)''\le0\), since its recurrence is a sum of terms \(g_j(t)n_{j-1}(s_j(t))\) with positive affine \(g_j'\), negative affine \(s_j'\), and already positive slope and nonpositive curvature in every lower physical step. Hence \(((e+t)^2n')'=Q_t(Q_t n)''\le0\), and \(n'>0\) follows backward from the strictly positive left slope at \(B\). In particular \(k=-n''\ge2n'/(e+t)>0\).

Activation also proves \(e\ge r>uv\). Indeed the degree-two lower bound for \(d\) with the two hazards and the cited \(h\) is
\[
d\ge u^2+v^2+h^2+uv+uh+vh\ge u^2+3v^2+2uv
 > (91/20)uv .
\]
The final strict inequality follows from \(2\sqrt3+2>91/20\).

## 2. A uniform pair-interface bound

Write
\[
 \mathcal F=\frac{n(v)-n(0)}{v}-\frac{n(u)-n(0)}u>0,\qquad
 \lambda=\frac{uv\,\mathcal F}{(1-u)^2}.
\]
Let \(N_{\rm old}\) and \(N_{\rm sw}\) denote the raw prefix functions including the lower prefix and the two compared hazards. For every input \(w\in[0,1)\), the score loss caused by the swap obeys the uniform bound
\[
 N_{\rm sw}(w)-N_{\rm old}(w)\ \ge\ -\lambda.                    \tag{1}
\]
This follows from precisely the pair-level algebra of [MIDDLE_PAIR §§1,3–4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b6206ae402259ca6768c1578b52257a9861b9814/unified-k/eight-lab/middle-pair/MIDDLE_PAIR.md) with \(w\) treated as a variable argument, **not as a physical higher hazard**. We give the derivation of the uniform extension because the earlier result used only a single physical \(w\).

Let \(t=1-w\), \(E=e+u+v+w\). For \((a,b)=(u,v)\) or \((v,u)\) put
\[
 y_a=a(1-b)t,\quad J_a=a+(1-a)bt,\quad x_a=a(1-bt),\quad
 C_a=\frac{a b^2 w t}{e+a+bt},\quad
 M_a=(a-y_a)n(y_a)+bw\,n(J_a)+C_a[1+n(x_a)-n(J_a)].
\]
The denominator \(E\) and all other terms of \(E N_{\rm ord}(w)\) agree after swapping. Directly from the recurrence, the lower-prefix branch sum corresponds to input \(s=1-(1-u)(1-v)t\), and the two extra edges and their crossing give \(M_a\). Thus \(E[N_{\rm old}(w)-N_{\rm sw}(w)]=M_u-M_v\). The possibly symmetric argument \(s\) may exceed \(B\), but no derivative there is used: its terms cancel exactly. All of \(x_a,y_a,J_a,u,v\) lie in \([0,B]\) for every \(w\in[0,1)\).

The non-crossing difference is exactly
\[
 uvt[n(y_u)-n(y_v)]+uvw[A_{y_v,J_u}-A_{y_u,J_v}],
 \qquad A_{\ell,h}=\frac{n(h)-n(\ell)}{h-\ell}.
\]
By the weighted-slope integral of MIDDLE_PAIR §3 with \(\rho=t\) (no assumption on \(w\)), the first divided by \(uvE\) is at most \(e\mathcal F/[E(1-u)(1-v)]\). For clarity, its proof compares cumulative signed measures against decreasing \(h(s)=(e+s)^2n'(s)\), with base measure \(ds/(e+s)^2\). The proposed coefficient \(t(1-u)(1-v)/e\) multiplying the integral on \([y_v,y_u]\) is no larger than the endpoint ratio \((e+y_v)(e+y_u)/[t e(e+u)(e+v)]\); if the interval ends before \(v\), the interior ratio is \((1-v)(e+t v(1-u))/(ve)\), which is also no smaller. These are the only potential negative minima of the cumulative measure. This proves the comparison by integration by parts.

The secant difference is bounded by \(\mathcal F/(1-u)^2\). Compare the uniform arguments \(y_v+s u\) and \(y_u+s v\) for \(s\in[0,1]\). Their difference is \((u-v)(s-t)\); discard the nonpositive secant contribution for \(s\ge t\), use \(s=t(1-\xi)\) for the rest, and apply monotonicity of \(k\) and
\[
 \mathcal F=(u-v)\int_0^1\int_0^1
      \xi\, k(\xi[v+\theta(u-v)])\,d\xi\,d\theta .
\]
The interpolated arguments after substitution are at least \((1-u)t[v+\theta(u-v)]\), giving the stated factor by stretching the weighted integral. Therefore this second part divided by \(uvE\) costs at most \(w\mathcal F/[E(1-u)^2]\).

For the crossing term put \(A_a=A_{x_a,J_a}\). If \(w=0\) both crossing terms vanish. With \(w>0\) the exact differences obey
\[
 C_u(1-vt A_u)-C_v(1-ut A_v)\le C_u vt(A_v-A_u).
\]
Here \(C_v/C_u=(u/v)(e+u+vt)/(e+v+ut)\ge u/v\). The normalized secant bound
\[
 A_v\le\frac{p_i+D/(e+x_v)}{e+J_v}
\]
uses \(((e+s)n)'(s)\le1+p_i\) (the differentiated LAST-SPLIT recurrence with nonnegative child slopes and the telescoping child weights) and the lower value \(n(s)\ge1-D/(e+s)\). If \(e\le1\) its numerator is at most \(p_i+r/e\le1\) and \((u+v)t\le e+J_v\) since \(e\ge uv\). If \(e>1\), the crude numerator \(1+p_i\) suffices because \((u+v)(1+p_i)\le(4/5-p_i)(1+p_i)\le4/5\). Thus \((u+v)tA_v\le1\) in every case, which justifies the displayed crossing inequality. All these estimates hold for arbitrary \(w\in[0,1)\); they did not use any order between the interface input \(w\) and the pair.

The interpolation between the start points of the two crossing secants is at least \((1-ut)[v+\theta(u-v)]\). The length difference of the two affine arguments at interpolation fraction \(s\) is \((u-v)(1-st)\). Monotonicity of \(k\) in the exact integral expression for the secants consequently gives
\[
 A_v-A_u\le\frac{2-t}{(1-ut)^2}\,\mathcal F.
\]
For example after \(s=1-\xi\), the weight is \(1-t+\xi t\); replacing the curvature by that at \((1-ut)[v+\theta(u-v)]\) makes its integral \((2-t)/2\), and comparing to the \(\xi\)-weighted representation of \(\mathcal F\) gives the bound. Since \(C_u/(uv)=vwt/(e+u+vt)\), \(vt/(e+u+vt)\le1/2\) and \(t(2-t)\le1\), this contributes at most \(vw\,\mathcal F/[2E(1-u)^2]\) after division by \(uvE\).

Together these three parts give
\[
 \frac{M_u-M_v}{uvE}\le
 \frac{e+w+vw/2}{E(1-u)^2}\mathcal F
 \le\frac{\mathcal F}{(1-u)^2}.
\]
The last inequality uses \(vw/2\le u+v\) for \(w<1\). Thus (1) holds uniformly over the full input range.

## 3. Exact stochastic transport through every higher prefix

Let \(I=i+2\) be the interface rank (length through the compared pair). For a higher prefix length \(j>I\) and input \(z\in[0,1)\), use the survival product \(P_j/P_I\) of exactly its added higher hazards and set
\[
 s_* = 1-\frac{P_j}{P_I}(1-z),\qquad Q_*=e+u+v+s_*,
 \qquad Q_j=r+p_j+z.
\]
Both \(s_*,Q_*\) are invariant after exchanging the pair. The combined contribution from children **at or below** the pair in the \(j\)-prefix recurrence is exactly the child sum of the interface recurrence at \(s_*\), because each gain matches
\[
 a_\ell[1-(P_j/P_\ell)(1-z)]
   =a_\ell[1-(P_I/P_\ell)(1-s_*)]\quad(\ell\le I)
\]
within each ordered vector, including the possibly different \(a_\ell,P_\ell\) of the pair. Its difference is therefore \(Q_*\,\Delta N_I(s_*)\): the interface's outside term \(Q_*-D\) cancels. An upper child \(\ell>I\) has invariant gain \(g_\ell\) and argument \(s_\ell\), invoking its shorter prefix \(\ell-1\). Consequently the exact difference is
\[
 Q_j\,\Delta N_j(z)=Q_*\,\Delta N_I(s_*)
        +\sum_{\ell=I+1}^j g_\ell\,\Delta N_{\ell-1}(s_\ell).      \tag{2}
\]
The weights normalize: \(\sum_{\ell=I+1}^j a_\ell P_j/P_\ell=1-P_j/P_I\) telescopically, so \(\sum_{\ell>I}g_\ell=(p_j-p_I)-(1-z)(1-P_j/P_I)=Q_j-Q_*\). All weights are nonnegative, \(Q_*>0\), each \(s_\ell\) lies in the physical lower cell, and \(0\le s_*<1\). Hence (2) is a convex combination. By induction it propagates the **one** bound \(\Delta N_j\ge-\lambda\) without repeated amplification or dependence on depth.

## 4. Strict improvement, equality, and scope

By LAST-SPLIT (5) only the two transposed root contributions and the higher-root raw coefficients can change. The two contribute the exact gain \(uv\mathcal F\). Each higher root coefficient costs at most its hazard times \(\lambda\). Therefore
\[
 \Delta(G-DH)\ \ge\ uv\mathcal F\left(1-\frac{S}{(1-u)^2}\right)>0.
\]
Indeed \(S\le A-u-v-p_i\), so
\[
 (1-u)^2-S\ge 1-A-u+u^2+v+p_i\ge79/100-A+v+p_i>0 ,
\]
as \(1-u+u^2\) decreases for \(0<u\le3/10\). Notice that the exact sufficient mass condition is simply \(S<(1-u)^2\); the broader \(A\le79/100\) is one convenient implication. If the pair is already last, the same statement follows directly from the two root terms and no higher proof is needed.

For a tie \(u=v=a>0\) at a strict-activation point, compare the two transpositions of \((a+\epsilon,a-\epsilon)\). The other hazards and \(r\) are fixed; product survival and sum agree between comparisons, \(D\) tends to its value at the tie, and remains admissible for small \(\epsilon\). If both directional perturbations are in the domain of the required curvature and auxiliary bounds, the positive gap divided by \(2\epsilon\) has a strictly positive limit by the weighted integral for \(\mathcal F/(u-v)\). The cap can be replaced by any nearby larger admissible cap for the purpose of this argument. This yields an improving antisymmetric derivative at the old frozen own odds, so the tie is not a stationary minimum. If a regularity hypothesis is only certified on a closed restricted domain not known to include the perturbation, use the strict-swap statement only.

For each fixed support the remaining load-bearing work is now the sign of \(n_i'''\) on the **lower** prefix; (2) is dimension-free in the number of higher hazards. The theorem alone does not prove that lower-prefix property, nor arbitrary seller equal profits. Any exact global application must also justify its scalar domain, the higher-hazard comparison required in §1, and the correct cap.

## Exact regression

Run `python3 -B verify_general_adjacent.py` with assertions enabled. It expands both swapped and unswapped profiles through a separate exact Fraction rank recursion. It checks the interface difference at four inputs per profile, including zero and \(999/1000\); the literal upper-child convex-combination identities in two longer upper prefixes; and the bound against the direct full-score change. Expected: **480 interface inputs, 120 root-score swaps**. The sampled signs do not prove a global third-derivative condition and are not used in the analytic argument. The source SHA-256 is `1e7e2277888f7969b7fd981db7bf00efc2ee4a3f6ced44f473e4f9e82bee891d`.
