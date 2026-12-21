# Sharper physical-child weight in the general adjacent exchange

Use the setup, lower-prefix hypotheses and local interface inequality of [GENERAL_ADJACENT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b3979c68d7d5f51fc5b1717291ad22b1b65d40a1/continuous/general-adjacent/GENERAL_ADJACENT.md). This short argument strengthens its final condition \(S<(1-u)^2\); it neither delivers the lower-prefix cubic signs by itself nor reduces the unrestricted problem to the diagonal family.

The stated component cap in the source, \(u,v\le.3\), is not needed for the general interface calculation; below it is sufficient to use \(u,v\le.32\). The general-input first-component comparison uses its arbitrary \(\rho\) bounds, which hold for \(u,v<1\); its optional unscaled check at \(\rho=1\) is unnecessary (and in any event its polynomial remains positive at \(u+v\le.64\)). The crossing and secant calculations use the exact factors \(1-ut\) and \(1-u\), not the coarser numerical constants of MIDDLE_PAIR. The strict positive slope source still requires \(K\le91/20\) and a physical auxiliary prefix.

Let \(i\) be the lower prefix length, \(u\ge v>0\) the adjacent pair, \(L=p_i\), \(e=r+L\), \(I=i+2\) and \(S\) the sum of hazards above the pair in the full vector. Assume \(A=L+u+v+S\le1\). The \(e>1\) crossing estimate still holds: using \(p_i=L\),
\[
 (u+v)(1+L)\le(A-L)(1+L)=A+(A-1)L-L^2\le A\le1<e.
\]
All other local inequalities up to the last two lines of GENERAL_ADJACENT §2 are unchanged. In particular at interface input \(w\in[0,1)\), before disposing of its numerator, the exact upper debit is
\[
 -\Delta N_I(w)
 \le \frac{uv\mathcal F}{(1-u)^2}
       \frac{e+w+vw/2}{e+u+v+w}.
 \tag{1}
\]
Here a positive debit corresponds to loss in the swapped tree. The last ratio is increasing in \(w\ge0\), since the derivative has positive numerator \((1+v/2)(u+v)+(v/2)e\).

When propagating to the actual root-score terms, not every fictitious input \(w\) is needed. A higher root term is \(a_j n_{j-1}(0)\). In its recursion, an upper child of generating rank \(\ell>I\) enters prefix \(\ell-1\) at \(z=a_\ell(P_{\rm parent}/P_\ell)(1-z_{\rm parent})\le a_\ell\). The same rule applies at every depth. Thus at every relevant propagation call of length \(j\ge I\), either the argument \(z=0\) or \(z\le a_\ell\) for a generating rank \(\ell>j\). At interface length \(I\) the claim below therefore follows directly; at \(j>I\) its effective input is
\[
 w=1-(1-z)P_j/P_I
 \le z+\sum_{I<q\le j}a_q \le S .
\]
The summands never include the generating rank \(\ell>j\) supplying the possible \(z\). Thus (1) evaluated at \(S\) bounds every interface term actually visited by the positive weights of GENERAL_ADJACENT (2). Induction down the finite higher subtree propagates this tighter bound unchanged; it does not assert an improved bound at arbitrary artificial inputs.

With the exact two root contributions giving \(uv\mathcal F\), the exchange now strictly improves whenever
\[
 \boxed{\, S(e+S+vS/2)<(1-u)^2(r+A)\,}. \tag{2}
\]
The same one-sided strict criterion excludes ties by the positive divided limit, as in GENERAL_ADJACENT, if it holds with strict slack in the physical comparison chamber. At an interior minimizer descent from the last pair gives a strictly higher hazard greater than \(v\) when this comparison is needed. The necessary higher-hazard and cubic prerequisites are still required for (2).

For a simpler sufficient condition depending only on maximum pair hazard and scalar shape, \(S\le A-u\), and \(e+S+vS/2=r+A-u-v(1-S/2)\le r+A-u\). Hence
\[
 (A-u)(r+A-u)<(1-u)^2(r+A) \tag{3}
\]
suffices (with weak inequality left also enough if \(v,S>0\)). The difference of right and left sides in (3) is the quadratic
\[
 (1-A)(r+A)+[2A(1-A)+r(1-2A)]u+(r+A-1)u^2.
\]
Equivalently its linear coefficient is \(2A(1-A)+r(1-2A)\). This direct polynomial bound may replace a fixed \(A\le.79\) rule. Its usefulness does not require arbitrary signed kernel ordering.
