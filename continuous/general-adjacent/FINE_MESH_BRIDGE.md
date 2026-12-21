# A fine-mesh condition without a fixed dimensional threshold

Use maximum seller cost 1 and separated high buyer \(H\) in the staircase parametrization, with switch \(w\), and cells \(w=c_0<c_1<\dots<c_n=1\); \(c_0=w\) here is a switch, not the seller's cost-zero atom. Equal high profits give
\[
 x=1-w/H,\quad r=\frac{w}{H-w},\qquad
 a_j=\frac{c_j-c_{j-1}}{H-c_{j-1}},\quad
 A=\sum_j a_j\le\sum_j-\log(1-a_j)=\log\frac{H-w}{H-1}.
\]
Every term \(a_j\le\Delta_j/(H-1)\), since \(c_{j-1}\le1\). This provides a simple numerical certificate for use of the fine curvature lemma, without needing a power expansion of each hazard.

For example assume only
\[
 21/10\le H\le43/20,\qquad 13/100\le w\le7/50,\qquad
 \max_j\Delta_j\le1/700 .
\]
Then \(r\ge(13/100)/(43/20-13/100)=13/202>1/50\), and each hazard is at most \((1/700)/(11/10)=1/770<1/750\). Also \((H-w)/(H-1)\le(21/10-13/100)/(21/10-1)=197/110\). Since \(1+3/5+(3/5)^2/2+(3/5)^3/6=227/125>197/110\), one gets \(A<3/5<79/100\). These strict margins support the tie derivatives without hazard-cap boundary concerns.

The continuous parameter enclosure from [FAMILY §4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/global/FAMILY.md) is strictly inside this explicit \((H,w)\) rectangle. [THEOREM](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/THEOREM.md) and [OPTIMAL-MESH](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/OPTIMAL-MESH.md) already guarantee eventual exact staircase, parameter convergence, and vanishing maximum cell width of every attaining pair. The family optimal ratio has odds at most its exact witness odds for eight costs and smaller by FAMILY-INTERIOR's one-step decrease. Thus once this rectangle and physical maximum cell width are certified for a global diagonal minimum, the fine-mesh curvature lemma and count-free upper transport prove its strict hazard order from the top downward. This produces a separate eventually-correct proof of the hazard-order **conclusion**, using only the qualitative mesh bound rather than the smooth all-orders adjacent expansion. An effective onset still requires a finite quantitative enclosure guaranteeing the rectangle and mesh width for **all** eligible global minima, not merely checking one exact feasible diagonal or an asymptotic sample. This does not replace the separate proof of eventual mass order.
