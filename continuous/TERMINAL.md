# No high-buyer price jumps on a terminal interval of an extremal seller

Consider true bilateral trade, independent nonnegative seller and buyer values, seller accepts at equality, buyer profit ties select the least acceptance. Consider a minimizing one-high pair as in the [support theorem](SUPPORT.md): seller CDF \(F\) on \([0,T]\) of mean \(m\), buyer atom H>T of mass q in (0,1), all other buyers V≤T. Finite first moments are automatic here. **Result:** for such a globally minimizing seller (with its high value H), there is a positive-length terminal interval on which the adverse high buyer always posts the actual reserve. On that interval her price-profit curve is continuous and nonincreasing, and the seller has no atoms there. Its profit need not be constant; this is not an equal-revenue characterization or a sharper numerical bound. Let \(P(r)=(H-r)F(r)\) and \(B(r)=\max_{p\in[r,T]}P(p)\), with the maximum attained by upper semicontinuity. For fixed reserve and buyer value, actual gains from trade equal optimal profit plus \(E(p)=\int_0^p F\) at the least optimal bid \(p\) (or zero on opt-out).

## 1. A complete single-gap comparison

Assume \(0\le a<b\le T\), \(F(a)=B/(H-a)>0\), \(F(b)=B/(H-b)\) for some \(B>0\), \(P(r)<B\) for \(a<r<b\), and \(P(r)\le B\) for \(r\ge b\) up to T. Thus \((a,b)\) is a high suffix-profit hole with two contacts and constant suffix record \(B\), and the least high optimal bid on every reserve in \((a,b)\) is exactly b. Define
\[
 \widetilde F(r)=\frac{B}{H-r}\quad(a<r<b),\qquad
 \widetilde F=F\quad\text{elsewhere}.
\]
It is a CDF: endpoint values match, the inserted profile is continuous and increasing, and \(F\le\widetilde F\). The total moved-area
\[
 \Delta=\int_a^b(\widetilde F-F)>0
\]
equals \(m-\widetilde m\). Here strict positivity follows already from right-continuity and strict inequality at any interior point. Let \(D(r)=\int_0^r(\widetilde F-F)\), zero through a and equal \(\Delta\) from b onward.

**Low offers outside the gap.** At reserves \(R>b\) (also \(R=b\)), every feasible price is outside the gap, so best-response sets are unchanged. At \(R\le a\), for every low buyer \(v<H\) any positive-profit inserted price \(p\in(a,b)\) is strictly dominated by bid a: the filled price profit is
\[
 (v-p)\widetilde F(p)=B\frac{v-p}{H-p},
\]
strictly decreasing in p for \(v<H\), and a is feasible with the corresponding profile. Old prices there were no more profitable. Thus the least optimal positive-profit bid is unchanged, and zero-profit optimal behavior remains opt-out. At a common bid \(p\), the new minus old **loss** is \(D(v)-D(p)\ge0\), since \(p<v\). For shutdown this change is \(D(v)\ge0\). This argument handles literal equality at a or b and buyers at a or b.

**High loss inside the gap.** For \(a<R<b\), the old least maximizing price is b, while the new one is R, each with profit B. Since \(H>b\), the change in high first-best gain is \(\Delta\). Its new minus old true loss is therefore exactly
\[
  \Delta+E(b)-\widetilde E(R)=\int_R^b \widetilde F(s)\,ds
  \ \ge\ \frac{B(b-R)}{H-R}=:\eta(R).
\tag{1}
\]
For \(R\le a\), old high optimum has profit at least B and its least bid is at or below a, since a is feasible and all later profits are no larger than B. It is unchanged by filling; previous raw-loss change \(D(H)-D(p)\ge0\) applies. For \(R\ge b\), there are no changes of feasible prices or profit; the loss likewise does not decrease, including high shutdown.

**Low loss inside the gap.** If \(v\le R\), both versions opt out and loss change \(D(v)\) is nonnegative. If \(R<v<H\), old positive optimal profit exists since \(F(R)\ge F(a)>0\). A new least maximizing bid in [R,b) must equal R, because the filled profit profile is strictly decreasing there. If instead the new least optimizer is at least b, its profit and price coincide with the old least optimizer: the modification can only raise profits inside [R,b), and any old profit-maximizing lower bid would remain at least tied, contrary to a new least optimizer at or above b. In this at-or-above-b case the loss does not decrease, by \(D(v)-D(p)\). If the new least bid is R, let the old least maximizer be \(p\ge R\) (possibly p=R), with \(\pi\) and \(\widetilde\pi\) the old/new optimal profits. The profit may change even when p=R. The actual missed-loss reduction is bounded by
\[
  L(R,v)-\widetilde L(R,v)
  =(\widetilde\pi-\pi)+\widetilde E(R)-E(p)-D(v)
  \le \widetilde\pi-\pi,
\tag{2}
\]
because \(E(p)\ge E(R)\) and \(D(v)\ge D(R)\). This keeps the low buyer's true price change, not just the relaxed profit. In this branch \(\widetilde\pi=(v-R)B/(H-R)\). For \(v\le b\), bound \(\pi\ge0\) to get \(\widetilde\pi-\pi\le\eta(R)\). For \(b<v<H\), the old bid b is feasible, giving
\[
 \widetilde\pi-\pi
 \ \le\ B\left(\frac{v-R}{H-R}-\frac{v-b}{H-b}\right)
 \ =\ \frac{B(b-R)}{H-R}\frac{H-v}{H-b}
 \ \le\ \eta(R).
\tag{3}
\]
This is valid even when a previously preferred higher bid remains optimal. At all exact reserve endpoints we already gave the outside comparison. No generic uniqueness of lowest bid below support is used; at positive profit the smallest price and least acceptance agree (if two positive bids have same acceptance, the lower is strictly better).

Combining (1)–(3), for \(R\in(a,b)\) the new aggregate true loss minus the old is at least
\[
 \eta(R)[q-\Pr(R<V\le T)].
\tag{4}
\]
For all other reserves it is nonnegative. Also each buyer benchmark change is
\[
 \widetilde m+\widetilde E(v)-m-E(v)=D(v)-\Delta\le0.
\]
It is strictly negative by \(\Delta\) when \(v\le a\); the high benchmark stays H. Therefore a global minimizer cannot have such a gap whenever
\[
   \Pr(a<V\le T)\le q,\qquad \Pr(V\le a)>0 .
\tag{5}
\]
Under these conditions all raw losses weakly increase, and the benchmark falls strictly, so the old positive minimal normalized loss genuinely increases. This is an exact sufficient condition to eliminate one gap, not an infinitesimal or all-posting approximation.

A sharper usable weighted form replaces the first inequality of (5) by
\[
 \sup_{a<R<b}{\bf E}\big[w_R(V){\bf1}_{R<V\le T}\big]\le q,\qquad
 w_R(v)=\begin{cases}
 (v-R)/(b-R),&R<v\le b,\\
 (H-v)/(H-b),&b<v<H .
 \end{cases}
\]
This follows directly from (2) and (3), and can exclude some holes even if their unweighted low tail is larger than q.

## 2. Sufficient exclusion near the top

In a global one-high pair, the high buyer shades for every \(R<T\) by the [no-efficient-suffix theorem](SUFFIX.md). This implies \(F(T-)=1\): if \(F(T-)<1\), then for \(r<T\) close enough to T the profit \((H-r)F(r)\) is strictly below \(H-T\), so reserve r would force the high type to bid T (or equivalent) efficiently, contradiction. In particular there is no seller top atom.

Choose the exact worst low buyer from the [exact threshold tree](TREE.md) for this seller and high value H. Its budget root uses seller costs \(c\le T\), with no atom at T; the first threshold satisfies \(T_H(c)\le c<T\) almost surely. All later states and inserted low buyers have values at most their parents, so this particular worst buyer has no atom at T. Its total low mass is positive, and its high mass q is positive. Thus there exists \(s<T\) such that \(\Pr(s<V\le T)<q\) and \(\Pr(V\le s)>0\) simultaneously. Equation (5) excludes every genuine two-contact hole \((a,b)\) with \(a\ge s\). This statement allows an initial noncontact hole starting below s, and excludes only holes whose left contact actually lies in the top portion. No inference that the whole high-profit curve is horizontal follows.

## 3. From individual holes to a terminal reserve-posting interval

For clarity, define \(P(r)=(H-r)F(r)\) and \(B(r)=\max_{p\in[r,T]}P(p)\) for \(r\in[0,T]\). The function \(P\) is upper semicontinuous and right continuous: a distribution function has upward jumps and bounded monotonicity, and \(H-r\) is positive and continuous. The function \(B\) is continuous:
* From the right at r<T, if any maximizer at r lies strictly later, it stays feasible for nearby higher reserves and the maximum stays unchanged. If the maximum is only attained at r (or choose the case with no later maximizer), \(P(r)=B(r)\) and the right continuity of \(P\) gives \(\liminf_{r'\downarrow r}B(r')\ge B(r)\). The reverse bound uses monotonicity.
* From the left, along reserves \(r_n\uparrow r\), choose maximizing prices \(p_n\ge r_n\). A subsequential limit \(p\ge r\) exists in the compact support, and upper semicontinuity gives \(\limsup B(r_n)\le P(p)\le B(r)\). The reverse bound again uses monotonicity. This includes the endpoint \(r=T\).

Hence the strict noncontact set \(O=\{r\in[0,T]:P(r)<B(r)\}\) is relatively open. Its components are intervals; possibly one contains 0, and \(T\notin O\). Take a component with endpoints \(a,b\), where a is a contact (all components except possibly the initial one have this property). For any \(r\) in the component, the earliest maximizing price exists, and is a contact strictly beyond r: if \(p>r\) is maximizing, \(B(p)=P(p)=B(r)\). It cannot occur inside the component. Thus it is at least b. By monotonicity, the suffix maximum is equal to \(B(b)\) on the interior; continuity and the contact endpoints give \(P(a)=P(b)=B(b)\). So the earliest maximizing price at every \(r\) in the component is b, and all hypotheses of §1 are met. A component ending at \(b=T\), including a possible initial component, would give the least maximizing price T at every interior r, contradicting no efficient suffix.

Use s selected in §2. There are no noncontact components with left endpoint at least s, since s may be chosen positive, making those left endpoints contacts and allowing §1. Any noncontact points above s can therefore belong to at most one component, the one extending from below s to above s (which includes the initial component if relevant). That possible component has right endpoint strictly below T. Thus there is \(s_*<T\) with no noncontact points on \((s_*,T]\). For every reserve there \(P(r)=B(r)\), so r itself is the least high optimizing bid. The common value function B is continuous nonincreasing, so P is continuous on this interval, and \(F(r)=P(r)/(H-r)\) is continuous there as well; at T the earlier direct top-atom argument gives no exception. By moving \(s_*\) slightly right if desired, one obtains a closed positive-length interval with the same property.

The condition excludes jumps only in this terminal portion. Interior gaps may remain where the weighted low-buyer tail in §1 is too large, and the stationary shape of a posting segment with strictly decreasing profit has not been determined.
