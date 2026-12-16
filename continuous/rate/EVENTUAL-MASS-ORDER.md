# The optimal positive-rank hazards and masses eventually increase strictly

This is a corollary of ALL-ORDERS and the exact family formulas, in the unrestricted finite-seller adverse-tie model. For all sufficiently large \(k\), along the unique normalized optimal staircase the positive-rank hazards \(\alpha_i=(F_i-F_{i-1})/F_i\) and positive seller masses \(u_i=F_i-F_{i-1}\), with \(1\le i\le n=k-1\), are both strictly increasing in \(i\). The separately retained atom at zero is not part of either comparison. No effective threshold or universal rearrangement inequality for arbitrary finite hazard vectors is asserted.

## 1. Strict decline of the active coefficient divided by seller density

Work at the limiting continuous parameters \((H,a)\), top 1. For \(a\le s\le1\) write \(D=H-s\), \(f=F'=L/D^2\), \(L=H-1\), \(E=\int_0^s F\), and \(t=E/L\). Let \(M=\delta_H+Q\) be the unnormalized continuous buyer. Define
\[
 T(s)=M((s,H]),\quad w(s)=\int(v-s)^+dM,\quad
 Z=\frac{w}{D},\quad M_2=\frac1{D^2}\int((v-s)^+)^2dM .
\]
The high atom guarantees \(Z\ge1\), \(M_2\ge1\). Put \(\eta=E(1)/L\). This is exactly FAMILY's endpoint variable \(h=b+\log[(H-a)/L]\), hence \(\eta<1\) from its certified enclosure. FAMILY's linear identity for the atomless low buyer reads
\[
 Z=1+\eta-tT,\qquad 0<t\le\eta .
\]
In particular \(tT\le\eta\).

Let \(N\) denote the active reserve prefix, \(g=\Gamma\), and \(d_0(s)=(1-g)Q([a,1])+\int_{(s,1]}(g-N(v))dQ(v)\). The positive coefficient \(A\) of ER-MESH is
\[
 \bar J=\frac A f=TN+d_0+N'(2Z_2/D-w),\qquad Z_2=D^2M_2 .
\]
Differentiate on the active interval, using one-sided derivatives at the endpoints. Here \(Q'=wf/E=fDZ/E\) denotes the low density, \(T'=-Q'\), \(w'=-T\), \(Z_2'=-2w\), and \((E^2N')'=gEf\). Since \(F=L/D\), \(F/E=1/(Dt)\). Therefore
\[
 \bar J'
 =2N'\left[T-2Z+M_2-\frac{2M_2-Z}{t}\right]
   +\frac{2gfD}{E}(M_2-Z).
\]
The last contribution is nonpositive since \(M_2-Z=-\int_{v>s} z(1-z)dM(v)\) for \(z=(v-s)/D\in[0,1]\). The high atom's contribution there is zero. For the bracket use the exact mass relation:
\[
 \begin{aligned}
 t[T-2Z+M_2]-(2M_2-Z)
 &=2t^2T+(1-2t)(1+\eta)-(2-t)M_2\\
 &\le 2t\eta+(1-2t)(1+\eta)-(2-t)\\
 &=\eta-1-t<0 .
 \end{aligned}
\]
Since \(N'>0\), this proves \(\bar J'<0\), uniformly with a negative margin on the compact active interval. All inputs are analytic there. Thus \(A'/A=f'/f+\bar J'/\bar J<2/D\). In particular, writing \(q=\sqrt A\), \(I=\int_a^1 q\), the functions
\[
 \phi_{\rm haz}(s)=\frac{I}{q(s)(H-s)},\qquad
 \phi_{\rm mass}(s)=\frac{I f(s)}{q(s)}
\]
have strictly positive derivatives on the closed active interval. This follows by taking logarithmic derivatives: they are \(1/D-q'/q>0\) and \(2/D-q'/q>0\), respectively.

## 2. Transfer to adjacent optimal cells

Let \(h=1/n\), \(t_i=ih\) now denote normalized load-grid positions (unrelated to the monetary normalized \(t=E/L\) above). By ALL-ORDERS, the optimal physical nodes and parameters can be approximated to any fixed order uniformly by a smooth trial path. In particular there are smooth functions \(S_0,S_1,S_2\) on \([0,1]\) with
\[
 c_i=S_0(t_i)+hS_1(t_i)+h^2S_2(t_i)+O(h^3),
 \qquad S_0=\Phi_{\theta_*}^{-1},
\]
and \(\theta_n=\theta_*+h\theta_1+h^2\theta_2+O(h^3)\). Taking the physical width and Taylor-expanding the seller CDF difference gives
\[
 \alpha_i=h\,\phi_{\rm haz}(S_0(t_i))+h^2 B_{\rm haz}(t_i)+O(h^3),
 \qquad
 u_i=h\,\phi_{\rm mass}(S_0(t_i))+h^2 B_{\rm mass}(t_i)+O(h^3)
\]
with smooth correction functions \(B_{\rm haz},B_{\rm mass}\). Indeed the exact staircase identity is \(\alpha_i=(c_i-c_{i-1})/(H_n-c_{i-1})\), and \(u_i=F_{\theta_n}(c_i)-F_{\theta_n}(c_{i-1})\) with \(c_0=a_n\) only for this calculation. The expansion remains valid for the first and last cells by the one-sided active germs. Here \(S_0'=I/q(S_0)>0\).

Subtract consecutive ranks. In either expression the leading difference is \(h^2(\phi'\circ S_0)S_0'(t_i)\), bounded below by a fixed positive multiple of \(h^2\) on the compact interval. Smooth second-order corrections change only by \(O(h^3)\), and both original remainders are themselves \(O(h^3)\) uniformly. This proves the strict order for all adjacent positive ranks once \(k\) is sufficiently large. A mere near-uniform \(O(h^2)\) bound on individual loads would not, by itself, justify this adjacent comparison; the smooth coefficient expansion is used.
