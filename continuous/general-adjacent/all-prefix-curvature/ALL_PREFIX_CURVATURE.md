# All-depth cubic curvature on a compact moderate-hazard domain

This extends the lower-prefix curvature premise of GENERAL_ADJACENT to **every finite lower-prefix length** in a specific compact domain. It uses two scalar interval partitions whose dimensions do not depend on the number of hazards. It is not a claim that global minimizers for every support size meet that compact domain.

Let \(0\le a_j\le3/10\) be any finite prefix of length \(i\), \(L=\sum a_j\), \(1/50\le r\le113/500\), \(0\le s\le51/100\), and \(L+s\le79/100\). Assume the auxiliary *mean* inequality
\[
 d(\mathbf a,s)=(1+r)\left[\frac1{(1-s)\prod_j(1-a_j)}-1\right]-L-s\le K_{\rm c}r,
 \qquad K_{\rm c}=\frac{44814591370690667}{10^{16}} .
\]
For **every** \(0\le D\le r\), consider the frozen raw coefficient \(n_i(s)\) from [LAST-SPLIT (2)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md). No relation between \(D\) and \(d(\mathbf a,s)\) is needed in this lemma. Then \(n_i'''(s)\ge0\); it is strictly positive whenever \(D+L>0\). Hazard ordering is not assumed.

## 1. Inductive domain and residue decomposition

For a child of hazard \(a=a_j\), \(p=\sum_{\ell<j}a_\ell\), \(T=\sum_{\ell>j}a_\ell=L-p-a\), put \(h=a\prod_{\ell>j}(1-a_\ell)\), \(t=h(1-s)\), and \(g=a-t\). The child \((a_1,\ldots,a_{j-1},t)\) has \(p+t\le p+a\le L\) and \(t\le a\le.3\). Its auxiliary mean inequality holds because the old child-extended vector is obtained from the original by decreasing one hazard \(a\) to \(t\), deleting the later hazards and deleting \(s\). The normalized mean \(d=(1+r)(1/q-1)-A\) increases in each hazard (differentiate, or compare its nonnegative power series after subtracting the first-order sum). Thus induction can use **the same compact domain and cap** from any parent to every descendant.

Write \(e=r+L,\ Q=e+s,\ V=r+p+t,\ c=r+p+h(1+e)\). As in the [three-prefix residue decomposition](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/middle-pair/MIDDLE_CURVATURE_RESIDUES.md), decompose each normalized raw function into a constant \(1+L\) and a finite sum of terms \(-\rho/(1-\ell s)\). The root term has \(\ell=-1/e\) and \(\rho=R_i/e\), where
\[
 R_i=D+\sum_j[h(1+e)-a]\,n_{j-1}(h(1+e)).                                      \tag{1}
\]
The child term \((\rho,\ell)\) is transported to
\[
 \ell'=-\frac{h\ell}{1-h\ell},\qquad
 \rho'=\rho\,\frac{(1-a\ell)h}{(1-h\ell)[1-(1+e)h\ell]}.                         \tag{2}
\]
To verify (1)–(2), for each child substitute \(h(1-s)\) into its denominator. Partial-fraction its contribution
\(-\rho[a-h(1-s)]/[(e+s)(1-\ell h(1-s))]\): evaluation at \(s=-e\) determines the common root pole, and evaluation at the other denominator's zero gives (2). The constants telescope by \(\sum_j h(1+p)=L\), exactly LAST-SPLIT. Terms with zero multiplier can be discarded; overlapping poles may be kept separate even when equal. The child cannot have a pole at \(h(1+e)\), since every positive child pole parameter \(\ell<1\) and \(h(1+e)<.605\); negative poles are no obstruction there.

Every non-root pole parameter is positive \(<1\) or negative with \(|\ell|\le3/7\), because a negative slope maps to a positive slope \(<1\), and a positive slope \(<1\) maps to magnitude \(\le h/(1-h)\le3/7\). All denominators in (2) are positive. In particular these sign conclusions do not assume positivity of the as-yet unbounded \(R_i\). Below we prove its positivity directly, so every nonzero residue is positive by induction.

## 2. Lower and upper root residue bounds

Let \(b_j=(1+e)h-a\), \(H_*=1-\prod_j(1-a_j)=\sum_jh\), \(M_i=D+eL\), and \(V_0=r+p+h(1+e)\), the extended evaluation in (1). LAST-SPLIT gives
\[
 n_{j-1}(h(1+e))=1-\frac D{V_0}+E_j,\qquad 0\le E_j\le p ,
\]
because its separate nonnegative child sum is at most \(p\) after normalization: use the upper weighted gain sum from LAST-SPLIT and divide by \(V_0\). All these extended arguments are \(<1\), so the basic raw-score estimates apply independent of whether those arguments remain in the cubic target domain.

For the upper bound use \(b_j^+\le e a\) and \(0\le n_{j-1}\le1+p\):
\[
 R_i\le D+e\sum_j a_j(1+p)
 \le D+eL(1+L/2)\le(279/200)M_i.
 \tag{3}
\]
Indeed \(\sum a_jp=\sum_{l<j}a_l a_j\le L^2/2\). This constant allows arbitrary hazard count and is not the unproved bound \(R_i\le M_i\).

For the lower bound, put
\[
 J=(1+e)H_*-L,\qquad b_+=[(1+e)L-e]^+,\qquad Z=[L-e/(1+e)]^+.
\]
Since \(\prod_{\ell>j}(1-a_\ell)\ge1-T\), \(b_j\ge a[e-(1+e)(L-p-a)]\), so \(p(-b_j)^+\le a b_+^2/[4(1+e)]\) by maximizing the resulting concave quadratic in \(p\). Also \(1/\prod_{\ell>j}(1-a_\ell)\ge1+T\) gives \(b_j\le h(r+p+a)\). Dividing by \(V_0\) shows
\[
 \sum_j b_j/V_0\le \sum_j h+\sum_j h[a-(1+e)h]^+/V_0.
\]
The positive bracket is at most \(a(1+e)(Z-p-a)^+\) by the lower suffix product bound. Since \(V_0\ge r+a(1+e)(1-L)\) and \(h\le a\), the corresponding summand is at most
\[
 \frac{(3/10)(1+e)}{r+(3/10)(1+e)(1-L)}\,a(Z-p-a)^+.
\]
For the last substitution use monotonicity of \(a/(r+\eta a)\) for \(\eta=(1+e)(1-L)>0\). Since the displayed positive part decreases in \(p+a\), the sum of the right rectangles is at most \(\int_0^L(Z-x)^+ dx=Z^2/2\). Consequently
\[
 U=L+\frac{(3/10)(1+e)\, Z^2}{2[r+(3/10)(1+e)(1-L)]}
 \quad\hbox{satisfies}\quad \sum_j b_j/V_0\le U .
\]
Together with the lower bound on \(E_j\)'s negative debit, this proves
\[
 R_i \ge D(1-U)+J-Lb_+^2/[4(1+e)].                                            \tag{4}
\]
The factor \(1+e\) is retained in \(U\); dropping it can give the wrong comparison. Use \(H_*\ge1-e^{-L}\ge L-L^2/2+L^3/6-L^4/24\). Divide the \(D=0\) estimate by \(L\) and extend to \(L=0\) by its explicit polynomial. This yields
\[
 W_0=r(1-L/2+L^2/6-L^3/24)
       +L(1/2-L/3+L^2/8-L^3/24)-b_+^2/[4(1+e)].
\]
Then \(R_i\ge D(1-U)+L W_0\). Our first scalar checker verifies \(W_0\ge(13/50)e\) and \(r(1-U-13/50)+L(W_0-(13/50)e)\ge0\) at every retained box. The check works because \(d(\mathbf a,0)\le K_{\rm c} r\) follows from the assumed activated auxiliary vector and the inverse survival is at least \(\exp(L)\). At \(D=0,r\) the previous two signs give \(R_i\ge(13/50)M_i\), and interpolation proves it for all \(0\le D\le r\). At \(L=0\), directly \(R_i=D\). We thus have the corrected root bounds
\[
                       (13/50)\,M_i\ \le R_i\le(279/200)\,M_i .                 \tag{5}
\]

## 3. Cubic transfer formula

The normalized signed cubic contribution of any term is \(-\rho\ell^3(Q/(1-\ell s))^4\); multiplying their sum by \(6/Q^4\) gives \(n_i'''(s)\). If the child term is normalized with its own \(V,t\), then by (2), \(1-\ell' s=(1-\ell t)/(1-h\ell)\), so the magnitude is multiplied by
\[
 W(\ell)=\lambda^4\frac{1-a\ell}{1-(1+e)h\ell},\qquad \lambda=Qh/V.                 \tag{4}
\]
The sign switches whenever both slopes are nonzero. For the child root \(\ell=-1/(r+p)\) the ratio factor is \((r+p+a)/c\). For any non-root child pole, bound the ratio separately on \([-3/7,0]\) and \([0,1]\) by the maximum of endpoint values, because it is linear fractional with no pole there. For the first factor \(\lambda^4\), \(h/a\le1/(1+T)\) and \(h\mapsto Qh/(r+p+h(1-s))\) is increasing. In the root debit ratio denominator use \(h\ge a(1-T)\); the same lower attenuation is used for the negative-slope denominator. The positive-slope denominator uses \(h\le a/(1+T)\). These separate bounds need no monotonicity of their product. The ratio of child and parent scale \(M_j/M_i=(D+(r+p)p)/(D+eL)\) increases in \(D\), since \(eL\ge (r+p)p\), and so is bounded by its endpoint \(D=r\).

The five-scalar transfer certificate checks \((L/a)W(\ell_{\rm root})(M_j/M_i)<8/67\) and \((L/a)W(\ell_{\rm nonroot})(M_j/M_i)<1/5\). These inequalities have polynomially extended coefficients at \(a=0\): \(\lambda^4/a=a^3[Q(h/a)/(r+p+h(1-s))]^4\). Its mask \(d\ge(1+r)(\exp(L-a)/[(1-a)(1-s)]-1)-L-s\) follows from the inverse-survival product of all other prefix hazards. Use a finite positive Taylor truncation and separate outward endpoints. The transfer bounds are therefore finite-dimensional regardless of \(i\).

## 4. The count-free induction

All root residues are nonnegative by (5), as are the transported residues by (2). Relative to its own \(M_j=D+(r+p)p\), the child root's absolute normalized cubic contribution is \(R_{j-1}/M_j\le279/200\). For the parent let \(E_i\) be the sum of absolute normalized cubic contributions over all nonroot paths. For \(L>0\), (4) and the two scalar constants in §3 give
\[
 E_i \le M_i\sum_j\frac{a_j}{L}
       \left(\frac8{67}\frac{279}{200}+\frac15\frac{E_{j-1}}{M_j}\right),
\]
taking the bound on a term with \(M_j=0\) to be zero (then all its hazards and \(D\) are zero). In particular the induction bound is
\[
 E_i\le \frac{279}{1340}\,M_i,\qquad
 \frac{279}{1340}=\frac{(8/67)(279/200)}{1-1/5}<\frac{13}{50}.
\]
The empty prefix has \(E_0=0\). If \(L=0\), all gains and transports vanish, so there is just the root term. Replacing signed nonroot contributions by the negative of their absolute sum is now conservative:
\[
 n_i'''(s)\ \ge\ \frac{6}{(r+L+s)^4}
             \left(\frac{13}{50}-\frac{279}{1340}\right)(D+(r+L)L)\ \ge 0 .
\]
This is strict for \(L+D>0\). A proof by telescoping the path constants is possible, but the above induction suffices: it always picks the same two coefficients and does not grow with depth or with the number of children.

## 5. Replay

    g++ -std=c++17 -O3 verify_all_prefix_root_residue.cpp -o verify_all_prefix_root_residue
    ./verify_all_prefix_root_residue
    g++ -std=c++17 -O3 verify_all_prefix_pole_transfer.cpp -o verify_all_prefix_pole_transfer
    ./verify_all_prefix_pole_transfer

Expected exact guard outputs:
\[
 (\mathrm{mask},\mathrm{proved},\mathrm{splits},\mathrm{depth})=
 (25,113,137,13),\quad(191230,309377,500606,38).
\]
Both use directed dyadic interval arithmetic at \(2^{-42}\), signed checked 64-bit endpoints and 128-bit intermediate products. This is not a floating-point scan. It strengthens four-prefix curvature in the given domain even without knowing the order of the lower hazards or a lower \(D\)-activation bound. A separate application may combine it with GENERAL_ADJACENT if it independently establishes the slope and tail assumptions there (including a higher hazard at least as large as \(v\), or the separately derived comparator). To obtain an all-\(k\) ordering theorem without the compact hypotheses, one must still prove those domain bounds or extend them, and this result says nothing about unrestricted seller reductions.
