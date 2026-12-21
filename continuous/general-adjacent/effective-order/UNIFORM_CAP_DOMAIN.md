# A count-independent compact chamber and effective strict hazard order

Put \(K_c=101/25\). **(1)** Every finite true staircase candidate at its own odds \(K<K_c\), with strict activation \(d<Kr\), satisfies
\[
 53/128\le A\le207/256,\qquad 1/40\le r\le23/128,\qquad
 0<a_j<1/4 \quad\text{for every rank }j.
\]
No ordering or hazard count is used in this statement. **(2)** Every minimizer in the true staircase family with \(k\ge12{,}501\) seller costs has strictly increasing positive-rank hazards and masses. This is an effective theorem for the diagonal family. It does **not** identify an unrestricted minimizer with a staircase at all such \(k\), solve any individual large-\(k\) value, or cover the smaller finite \(k\) left open.

## 1. Universal candidate masks

Use FAMILY-INTERIOR notation: \(A=\sum a_j\), \(p_i=\sum_{j\le i}a_j\), reciprocal survival \(P=q^{-1}\), \(C=(1+r)P\), \(d=(1+r)(P-1)-A\). The exact odds are \((C+dH)/G\), with \(G,H>0\). As \(K<K_c\), strict activation gives \(d<K_c r\), and the comparison residual satisfies \(C+dH-K_cG<0\).

The first bound \(A\le G\le A+A^2/4\) is FAMILY-INTERIOR (1). More explicitly its gain estimate is \(G\le A+(A^2-S_2)/4\) with \(S_2=\sum a_j^2\): \(G=\sum a_j n_{j-1}(0)\) at \(D=0\), and the cited \(n_i(0)\le1+p_i/2\) gives the result since \(2\sum a_jp_{j-1}=A^2-S_2\). Also \(P\ge e^A>1+A\). If a given hazard is at least \(b>0\) then \(P\ge e^{A-b}/(1-b)\) and \(S_2\ge b^2\): write \(P\ge e^{A-a_j}/(1-a_j)\) and use monotonicity of \(e^{-t}/(1-t)\). The first crude outer bounds are \(A>1/4,A<7/4,r<11\): combine \(C\ge1+A\) with \(C<K_c(A+A^2/4)\); activation forces \(P<K_c+1\) since \(P-1-A>0\), so \(e^A<K_c+1\); and \( (1+r)(1+A)\le C<K_c(A+A^2/4)\). The exact univariate endpoint tests are in the checker.

For a sharper gain bound, LAST-SPLIT's positive recursion at \(D=0\) gives \(n_i(0)\le1+\sum_{j\le i}a_jp_{j-1}/(r+p_i)\le1+p_i^2/[2(r+p_i)]\). The increasing function \(f(z)=z^2/(r+z)\) permits a left-rectangle bound with the partitions \(p_i\), giving
\[
G\le A+\tfrac12\int_0^A f(z)\,dz .
\]
Convexity \(f''(z)=2r^2/(r+z)^3\) gives the exact four-panel trapezoid upper bound used by the code.

The contribution of all first-generation children to \(H\) is \(H_0=\sum a_j/(r+p_{j-1})\). Jensen and their weighted mean \( (A^2-S_2)/(2A)\le A/2\) give \(H_0\ge A/(r+A/2)\). Comparing left and exact integrals on each interval of width \(a_j\) gives the stronger
\[
 H_0\ge \int_0^A\frac{dz}{r+z}+\frac{S_2}{2(r+A)^2}
 \ge \frac A4\sum_{j=1}^{4}\frac1{r+(2j-1)A/8}+\frac{S_2}{2(r+A)^2}.
\]
The first surplus is at least the integral of \( (z-p_{j-1})/(r+A)^2\) on each cell; the four midpoint rectangles are lower by convexity. In the tree, all deeper node factors counted by \(G-A\) contribute corresponding factors to \(H-H_0\) divided by \(r+b_{\rm node}\), with \(0\le b_{\rm node}\le A\) by TRUE-RADIAL. Consequently \(H-H_0\ge(G-A)/(r+A)\).

Three exact covers now suffice:

1. A dyadic scalar cover uses \(P\ge e^A\), strict activation and the crude gain bound. The rational exponential enclosure follows from its positive Taylor series and geometric tail. Expected visits/excluded/retained **401/148/53**.
2. A \(1/4096\) grid in \(A\) uses a rational lower \(P_{\rm lo}\) and upper \(G_{\rm hi}\), computed at the proper endpoints. Activation and clearance bound \(r\) to a closed interval containing all strict candidates. Lower-bound the residual by \(C+d A/(r+A/2)-K_cG\); after multiplying by \(2r+A_{\rm lo}>0\), the lower bounding scalar quadratic is minimized at its clipped exact vertex. The lower bound for \(d\) can be negative at box corners, so equivalently first use \(d_{\rm lo}\) with the positive \(A_{\rm lo}/(r+A_{\rm lo}/2)\): if \(d_{\rm lo}<0\) its contribution is just a negative lower bound; if \(\ge0\) direct substitution works by monotonicity. Expected **2,530** surviving slabs enclosing \(759/2048\le A\le253/256\); no survivors with \(a_j\ge37/100,\ r\le31/2000\) or \(r\ge2/5\), each tested individually.
3. A \(1/512\) nested grid uses the sharper gain and root/deeper weight bounds. Importantly, at a physical candidate \(d/(r+A)-K_c<0\), by strict activation. Thus replace \(G\) first by \(G_{\rm hi}\) in
\[
 F_{K_c}\ge C+dH_0+d\,(G-A)/(r+A)-K_cG.
\]
After that replacement use \(d\ge\max(0,d_{\rm lo})\) and lower endpoints for the now nonnegative weight pieces; the extra term uses \((G_{\rm hi}-A_{\rm hi})/(r_{\rm hi}+A_{\rm hi})\), which is nonnegative because \(G_{\rm hi}\ge A_{\rm hi}\) by its construction on the slab. Expected **7,028** possible cells, all in the final claimed \((A,r)\) rectangle. There are **no** survivors if some hazard is at least \(b=1/4\).

## 2. Count-free cubic signs on the enlarged radius chamber

Use the already proved residue argument in [ALL_PREFIX_CURVATURE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b3979c68d7d5f51fc5b1717291ad22b1b65d40a1/continuous/general-adjacent/all-prefix-curvature/ALL_PREFIX_CURVATURE.md). The following altered data are what the new checkers establish: \(0\le a_j\le.3,\ 1/40\le r\le3/16,\ L+s\le13/16,\ 0\le s\le.51,\ d(\mathbf a,s)\le K_c r,\ 0\le D\le r\), where \(L\) is the sum of the finite lower-prefix hazards. Then \(n_i'''(s)\ge0\), strictly if \(D+L>0\), uniformly in the prefix length \(i\). The descent to each child still stays in the same domain, since \(r\) is unchanged and the normalized auxiliary mean \(d\) is coordinatewise increasing.

With the symbols of that proof, \(e=r+L\le1\) and \(h(1+e)\le(3/10)\cdot2=3/5\), so all its algebraic pole identities and signs still apply. The root lower bound \(R_i\ge(13/50)M_i\), \(M_i=D+eL\), uses unchanged polynomials and altered radius/sum/cap bounds; `verify_uniform_root.cpp` checks these exact inequalities. Root upper `(279/200) M_i` is **not** inherited: because \(L\le13/16\), instead \(R_i\le D+eL(1+L/2)\le(45/32)M_i\). The transfer bounds for child root and deeper poles are still \(8/67\) and \(1/5\) after weighting by \(a_j/L\); `verify_uniform_transfer.cpp` checks these at the new cap/ranges, using the same exact dyadic operations as the prior proof. Consequently total absolute normalized nonroot debit is at most
\[
 (8/67)(45/32)M_i/(1-1/5)=(225/1072)M_i<(13/50)M_i.
\]
At \(L=0\) the function is just \(1-D/(r+s)\), so the nonroot induction need not divide by zero. The two directed exact engines report **36/110/145/15** and **62911/90112/153022/31** (excluded, positive, split, maximum split depth).

## 3. Effective order in both hazards and masses

By [the finite witness](EFFECTIVE_WITNESS.md) and FAMILY-INTERIOR, each true staircase family minimum for \(k\ge12{,}501\) is attained in the interior, strictly activated, and has actual odds \(K<K_c\). Apply §1. The highest pair is strictly increasing by [LAST_PAIR_ORDER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/66a8ed4f459d4b25600439394b096fbd1fba0624/unified-k/eight-lab/tail-pairs/LAST_PAIR_ORDER.md), whose slope bound holds at this \(K<91/20\).

Proceed down one adjacent pair at a time. If \(u\ge v\) with a nonempty already strictly increasing suffix, at least the first hazard of the suffix strictly exceeds \(v\) (this is the preceding comparison in the descent). For \(B=u+(1-u)v\), the fused auxiliary mean remains below \(d_{\rm original}\) by GENERAL_ADJACENT §1, since appending a higher hazard at least \(v\) increases the old unfused mean by more than \(uv\). For the lower prefix sum \(L\), this gives \(d(\mathbf a,s)\le d(\mathbf a,B)<K_c r\) on \(0\le s\le B\). Also \(L+B\le A\le207/256<13/16,\ B<.51\), and the remaining radius and component conditions of §2 hold. Thus all the curvature signs used by the general adjacent proof apply.

For clarity, the published GENERAL_ADJACENT note states \(A\le.79\) as a sufficient condition, rather than this chamber. Inspection of its proof shows the only other use of a bound on \(A\) is in the \(e>1\) crossing-line estimate of §2. Here \(e=r+L\le3/16+13/16=1\); its \(e\le1\) argument applies. Its final exact sufficient margin is instead
\[
 (1-u)^2-S \ \ge\ 1-A-u+u^2+v+L\ >\ 13/16-207/256\ >0
\]
for \(u<1/4\) and \(S\) the sum of higher hazards. Therefore strict inversions strictly lower the comparison residual upon swapping, and strictly lower own odds (original comparison equals old own odds), impossible at a minimum.

If \(u=v\), use the proof's antisymmetric perturbations. Radius and sum do not change, the hazard cap is strict, the higher hazard remains strictly greater than both for small steps, and strict activation at the frozen old \(K\) persists by continuity. The third derivative applies throughout the needed auxiliary range and the weighted integral for the strict concavity gap has positive divided limit. The residual thus has an improving derivative at the tie, also impossible. Descending induction proves strictly increasing hazards at **every** minimizing diagonal. Positive-rank masses are \(f_j=q a_j/P_j\) with \(P_j\) strictly decreasing, so they too increase strictly. The atom at zero is excluded from the order claim.

### Replay and scope

Run `python3 -I verify_uniform_compact.py` and build each `verify_uniform_{root,transfer}.cpp` with a C++17 compiler providing signed `__int128`. The finite witness is in `verify_reference_witness.py`. The analytic dependencies are [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md), [LAST-SPLIT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md), [TRUE-RADIAL](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md), and [GENERAL_ADJACENT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b3979c68d7d5f51fc5b1717291ad22b1b65d40a1/continuous/general-adjacent/GENERAL_ADJACENT.md). No external package or optimization solver is needed.

The known non-effective result on eventual unrestricted optimizing staircases is separate. Combining it with a new explicit threshold for **diagonal** order does not make the existing unrestricted staircase-reduction threshold effective.
