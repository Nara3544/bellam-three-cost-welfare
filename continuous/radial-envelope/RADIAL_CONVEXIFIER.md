# Global convexification of the radial comparison

Work in the fixed-hazard true diagonal family and notation of [RADIAL_ENVELOPE](RADIAL_ENVELOPE.md): \(D_K(r)=(1+r)Q+(d_0+d_1r)H(r)-KG(r)\), \(r>0\), \(Q=1/q>0\), comparison odds \(K>0\) fixed. This is a radial projection for a fixed hazard vector and not a joint hazard convexity or global eight-cost proof.

## 1. Strong convexity after a linear multiplier

By TRUE-RADIAL §4, write \(D_K(r)=Qr+c+\sum_p C_p/(r+p)\). Its residues in \(p\) order have at most one switch, from positive to negative; its zero-pole residue is positive. Choose any \(t\ge0\) that lies between all positive and negative pole coordinates. For example, choose \(t\) equal to the largest positive pole, or use the sign-expression bracket below. If there are no negative poles, any \(t\) at least the largest positive pole suffices. Exact algebra gives
\[
 W(r):=(r+t)D_K(r)
 =Qr^2+(c+tQ)r+ct+\sum_p C_p+\sum_p\frac{(t-p)C_p}{r+p}.
\]
Every residue of \(W\) is nonnegative. All derivatives exist for \(r>0\) and
\[
 W''(r)=2Q+2\sum_p\frac{(t-p)C_p}{(r+p)^3}\ge 2Q.
\]
For every \(r,r_0>0\), integrate twice on their segment:
\[
 W(r)\ge W(r_0)+W'(r_0)(r-r_0)+Q(r-r_0)^2.
\]
Consequently the fixed-hazard sign test
\[
 4Q W(r_0)\ \ge\ W'(r_0)^2
\]
suffices for \(D_K(r)\ge0\) at every positive radius, without any sign condition on \(Q-D_K'(r_0)\). Strict inequality gives strict positivity. For a restricted radius interval, clamp the vertex to that interval rather than minimizing over the full real line. For an entire hazard box, a uniform admissible \(t\), a lower bound \(Q_{\rm lo}>0\), a lower bound on \(W(r_0)\), and upper bounds on \(|W'(r_0)|\) suffice. \(W'(r_0)=D_K(r_0)+(r_0+t)D_K'(r_0)\) needs at most a first derivative; no radial Hessian enclosure is required.

All \(W^{(j)}\) for \(j\ge3\) have sign \((-1)^j\) or are zero. \(W'\) is strictly increasing, allowing secure first-derivative bisection for its unique interior zero if it has one. \(W\to+\infty\) as \(r\to+\infty\). If \(t>0\), then \(W\to+\infty\) as \(r\to0^+\) because \(C_0>0\); when \(t=0\), \(W\) extends finitely to 0 and the constrained minimum may be at that endpoint. The sign equivalence uses \(r+t>0\), so no conclusion about a boundary radius in the economic model is needed.

## 2. A useful separator and how to use approximations safely

The continuous sign expression \(B(p)=d_0-d_1p-K\nu(p)\) is strictly decreasing up to \(\min(1,p_{m-1})\) by TRUE-RADIAL §§3–4; it is negative at every \(p\ge1\). If \(B(p_{m-1})\ge0\), take \(t=p_{m-1}\). Otherwise choose its unique zero prior to \(\min(1,p_{m-1})\) (negative at \(p=1\) if reached). This is one convenient continuous separator. There is no need for an exact algebraic root if a verified rational separator is known by directly computing signs of the discrete residue coordinates.

The one-sided cutoff from RADIAL_ENVELOPE §3 only bounds the positive pole coordinates from above. It does **not** generally give an admissible separator for this stronger assertion; it must not exceed any negative pole coordinate. A cheap enclosure of \(B(p)\) can bracket the transition before evaluating individual uncertain poles. Indeed the secant bound (6) in TRUE-RADIAL gives
\[
 \Lambda(p)\le \nu(p)\le l(p)/P_i ,
\]
where \(i\) is the step of \(p\), and for an exact breakpoint use the left limit. The upper bound follows from \(\nu=l+\sum_jg_jQ_{\rm sec}(b_j)\), \(0\le Q_{\rm sec}\le(1-P_i)/P_i\). Thus \(d_0-d_1p-Kl(p)/P_i\) is a lower bound on \(B\) and \(d_0-d_1p-K\Lambda(p)\) an upper bound. If a rational \(t\) used in a uniform proof is not independently checked to separate all possible signs, use the preceding one-sided radial envelope instead, not this convexification.

## 3. Replay

With the prior checker alongside, run `python3 -B verify_radial_convexifier.py` with assertions enabled. Exact random examples check sign-equivalent multiplication, derivative identities, the global tangent quadratic, and positive, negative and zero separator-residue cases. The analytical proof is the decomposition above, not the finite examples.
