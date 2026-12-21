# Effective finite equal-revenue witness at odds 101/25

**Scope.** There is an explicit member of the true staircase family with exactly 12,501 seller support points and best-reserve welfare ratio strictly below \(101/126\), i.e. odds \(K<101/25\). Thus the same strict upper bound holds for both the true staircase minimum and the unrestricted infimum with **at most** \(k\) seller costs, for every \(k\ge12{,}501\). The staircase minimum using exactly \(k\) costs is strictly decreasing by FAMILY-INTERIOR, so the bound applies there as well. This is a sufficient support count, not an estimate of the smallest possible count. No lower bound on the welfare ratio or reduction of the unrestricted problem follows from this witness alone.

## 1. Construct the continuous reference and round the seller

Use the two **exact rational decimal** literals \(b_0,h_0\) in `verify_reference_witness.py`, the same reference point as in FAMILY. Set \(x=\exp(h_0-b_0)\), \(Y=(1+b_0)x\), \(\mathcal H=Y/(Y-1)\), \(a=b_0x/(Y-1)\). On \([0,1]\) put
\[
F(s)=(\mathcal H-1)/(\mathcal H-\max(a,s)),\qquad p=F(0)=1/x,
\quad f(s)=F'(s)\ (a<s<1),\quad E(v)=\int_0^v F(s)\,ds .
\]
Continue \(F=1\) above 1, put \(m=1-E(1)\), and write \(M=\delta_{\mathcal H}+Q\) for the continuous buyer, in units of its one high atom. Let \(B=\int(m+E)\,dM,\ L=\int E\,dQ,\ g=1-L/B,\ \lambda=1-g\). The directed reference check proves
\[
\begin{split}
2.119835&<\mathcal H<2.12,\quad .1347338<a<.134734,\\
.564119&<p<.564121,\quad .2829<m<.283,\quad
.801503735<g<.801503736.
\end{split}
\]
There is no optimization or assumption that the exact decimal point is a global minimizer.

Choose \(n=12{,}500\) and cells \(c_i=a+i(1-a)/n,\ 0\le i\le n\). Put mass \(p\) at zero and \(u_i=F(c_i)-F(c_{i-1})>0\) at \(c_i,\ 1\le i\le n\), and write \(F_n,E_n,m_n\) for its CDF, gain function and mean. The first boundary \(c_0=a>0\) is not a seller atom. Put \(\ell=(1-a)/n\). This is exactly the normalized staircase with high value scaled to one, \(q=p\), \(P_i=p/F(c_i)\), \(a_i=1-P_i/P_{i-1}\) and high-normalized \(x_{\rm tree}=(\mathcal H-a)/\mathcal H\). Then \(c_i/\mathcal H=1-P_i x_{\rm tree}\), \(0<x_{\rm tree}<1\), and \(u_i=q a_i/P_i\). The round-up buyer is precisely UPPER-AUDIT's finite tree, equivalently TRUE-RADIAL after that scaling. In particular its reserve-zero loss realizes the actual optimal ratio, not a clipped coefficient. Its finite buyer measure \(M_n=\delta_{\mathcal H}+Q_n\) satisfies
\[
 \int(E_n-K_n)\varphi\,dM_n=E_n(\mathcal H)\varphi(\mathcal H),\quad
 K_n\varphi(v)=\sum_{c_i<v}u_i(v-c_i)\varphi(t_i(v)),\quad
 t_i(v)=c_i-\ell(v-c_i)/(\mathcal H-c_i).
\]
The continuous counterpart has \(K\varphi(v)=\int_a^1(v-s)^+\varphi(s)f(s)\,ds\). Write \(B_n=\int(m_n+E_n)\,dM_n,\ L_n=\int E_n\,dQ_n,\ g_n=1-L_n/B_n\).

## 2. A Lipschitz bound for the continuous adjoint

Let \(N\) solve \((E-K)N=gE-\lambda m\) on \([a,\mathcal H]\). The inverse exists by \(\lVert K/E\rVert_\infty\le1-p<1\). Its value at \(\mathcal H\) is one by the continuous adjoint identity. At \(a\), \(N(a)=g-\lambda m/(pa)>0\), as checked from the directed rational brackets above. The smooth one-sided derivative satisfies
\[
 E(v)^2N'(v)=p\lambda m+g\int_a^{\min(v,1)}E(s)f(s)\,ds .
\]
For example, differentiating \(EN\) twice on \((a,1)\), \(K''N=fN\) and \(E''=f\) cancel the undifferentiated \(N\)-terms, giving \((E^2N')'=gEf\). At \(a\), \(K=K'=0\), \(E=pa,E'=p\), which gives the initial constant. \(E'\) and \((KN)'\) are continuous at 1, so the derivative continues with constant numerator above 1. Thus \(0<N\le1\), and \(N\) has Lipschitz constant at most
\[
 \Lambda=\max\!\left( \frac{\lambda m}{p a^2},\frac{g}{2(\mathcal H-1)} \right).
\]
To see the stronger maximum instead of the sum, for \(v\le1\) use \(f(s)=F(s)^2/(\mathcal H-1)\) and \(F(s)\le1\):
\[
 \int_a^v E(s)f(s)\,ds
 \le \frac1{\mathcal H-1}\int_a^v E(s)E'(s)\,ds
 =\frac{E(v)^2-E(a)^2}{2(\mathcal H-1)} .
\]
The resulting \(N'(v)\) bound is a convex combination of the two constants in \(\Lambda\); above 1 the derivative only decreases.

## 3. Debit from the fixed continuous adjoint

Let \(\mu=m_n-m\ge0\) and \(e(v)=E(v)-E_n(v)\). Rightward transport within each cell gives
\[
 e(v)=\sum_i\int_{c_{i-1}}^{c_i}f(s)\big[(v-s)^+-(v-c_i)^+\big]\,ds,\quad
0\le e(v)\le\mu=\sum_i\int_{c_{i-1}}^{c_i}f(s)(c_i-s)\,ds
\le (1-p)\ell/2 .
\]
The last inequality holds separately in each cell because \(f\) is increasing and \(c_i-s\) decreasing; pair points equally distant on either side of the midpoint, or apply the reversed integral Chebyshev inequality.

With \(U(v)=gE_n(v)-\lambda m_n-(E_n-K_n)N(v)\), the finite adjoint identity and \(N(\mathcal H)=1\) give \(g_n-g=-\int U\,dM_n/B_n\). Algebraically
\[
 -U=(g-N(v))e(v)+\lambda\mu+(K-K_n)N(v).
\]
Split the last term cell by cell into
\[
 \begin{split}
 (K-K_n)N(v)&=\sum_i\int_{c_{i-1}}^{c_i} f(s)\big[(v-s)^+-(v-c_i)^+\big]N(s)\,ds\\
 &\quad+\sum_{i:c_i<v}(v-c_i)\int_{c_{i-1}}^{c_i} f(s)[N(s)-N(t_i(v))]\,ds .
 \end{split}
\]
All nonzero terms in the first line have \(s<v\) so \(N(s)\le N(v)\), including a cell intersecting \(v\). The first line is thus at most \(N(v)e(v)\). In an active cell \(t_i(v)\ge c_{i-1}\) since \(v\le\mathcal H\), and
\[
 N(s)-N(t_i(v))\le\Lambda(s-c_{i-1}),\quad
 \int_{c_{i-1}}^{c_i} f(s)(s-c_{i-1})\,ds\le
 \tfrac12 u_i\ell(1+\ell)^2 .
\]
For the second bound, the integral is at most \(\ell^2\max f/2\), whereas \(u_i\ge\ell\min f\) and \(\max f/\min f=(1+\ell/(\mathcal H-c_i))^2\le (1+\ell)^2\) since \(\mathcal H-1>1\). Thus
\[
 -U(v)\le \mu+\tfrac12\Lambda\ell(1+\ell)^2 K_n1(v)
 \le \tfrac12(1-p)\ell[1+\Lambda(1+\ell)^2 E_n(v)].
\]
Here \(g e+\lambda\mu\le\mu\), and \(K_n1=E_n-pv\le(1-p)E_n\) since \(E_n(v)\le v\). Divide the integrated upper bound by \(B_n\): the ratios of the two coefficients to the positive terms \(m_n\) and \(E_n(v)\) are bounded separately, with \(m_n\ge m>0\). In particular
\[
 g_n\le g+\frac{(1-p)\ell}{2}\max\big(1/m,\Lambda(1+\ell)^2\big)<101/126 .
\]
`verify_reference_witness.py` evaluates the strict last inequality over the stated rational brackets (in fact a margin above \(7/10^7\)). It does not enumerate any tree nodes, nor does it use an unquantified asymptotic error.

## Dependencies and replay

* [FAMILY and its exact checker](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/global/FAMILY.md): continuous reference law, \(g\), exact decimal input coordinates.
* [UPPER-AUDIT §§1–4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/UPPER-AUDIT.md): actual finite buyer, adverse ties, exact adjoint identity, pure support count.
* [TRUE-RADIAL](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md) and [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md): same staircase normalization, interior family attainment and strict decrease.
* Run `python3 -I verify_reference_witness.py`; no external packages. Arithmetic is directed integer/fraction, assertions must stay enabled.
