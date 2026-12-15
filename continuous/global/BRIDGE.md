# From the projected bounds to complete posting

This note states the exact dependencies. It is a computer-assisted proof using the linked, independently replayed certificates, not a claim about the numerical optimizer. It treats true welfare, independent nonnegative values and costs, seller acceptance at equality, least-acceptance optimal buyer ties, and adverse shutdown at zero profit. Its quantitative inputs are the separately checked **projected seller** estimates in the table below, the separate **large-S exclusion** for $S\ge54$ at the stated target, and the standalone integer checker in the startup-verification note. The analytic parts use the global one-high support theorem and canonical feasibility. They do not need the original seller to have a density or an initial support gap. The physical-coordinate weighted-tail and hole-filling notes are not needed.

## 1. Original and projected coordinates

Take a globally minimizing compact one-high pair as in the support theorem. Write $\gamma=\Gamma$, $\lambda=1-\gamma$, $A=\gamma/\lambda\le501/124<4.05$ by [Bellam v2, Theorem 5](https://arxiv.org/html/2612.03036v2#S5). Scale all values to set the seller mean to $m=A$; this is possible because the seller is nondegenerate. Write $T$ for the highest cost and $H>T$ for the separated high buyer. Normalize the buyer to one unit at $H$ and a finite low measure on $[0,T]$. Put $E(r)=\int_0^rF$, $S=E(H)=H-A$, $t=E(T)$. The canonical prefix vanishes through activation level $E(\ell)=1$. Its restriction below $T$ padded at $T$ is pointwise feasible against all these buyers. Since all deterministic reserves incur loss at least $\lambda$ times first best, every buyer type is tight almost surely under this padded law. In particular the high has average shaded loss $\lambda H>0$, hence $1<t<S$; every low type has level at least 1 almost surely because $E(v)<\lambda(A+E(v))$ below 1. Write $Q$ for the low measure in **level coordinates**, $b=Q([1,t])$. Moreover the pad at $T$ is strictly positive by the support theorem. Thus the maximum aggregate realized gains from trade over all reserves equal their value at $T$, namely $S$; every reserve earns at most this.

On $[1,S]$ let $r(z)=E^{-1}(z)$, $x(z)=1/F(r(z))$, and $Y(z)=H-r(z)=\int_z^Sx$. These formulas hold with seller atoms since $F$ is right continuous and bounded below by a positive constant on the active prefix, so the inverse is Lipschitz and has derivative $x$ a.e. For clarity define
$$
 P_0(z)=Y(z)/x(z),\quad P(z)=\max_{u\in[z,S]}P_0(u),\quad
 g(z)=P(z)-P_0(z),\qquad G(z)=S-z-P(z).
$$
The complete definitions and elementary facts are given in the [level-space projection note](LEVEL.md), §§1 and 4. In brief $P$ is a nonincreasing 1-Lipschitz function, $G$ is nonnegative and nonincreasing. A contact is a point $P=P_0$. The holes $\{P>P_0\}$ form an at most countable union of relatively open intervals. Each has a right contact $d$ and $P$ is constant through the hole. High bids use level $d$ there and the reserve level at contacts, including adverse equalities. The only possible hole without a left contact in this domain is $[1,d)$. A contact at 1, even if approached by holes from below or above, is not in that exceptional case. A physical noncontact at reserve zero requires no special convention, since we only use original reserve levels at least 1 and a left limit at 1.

On the terminal interval $[t,S]$ one has $P=S-z$, $x=1$. Solve $(\log\bar Y)'=-1/P$ backwards from this terminal interval, with $\bar Y=S-z$ there. Then $\bar x=\bar Y/P$ is absolutely continuous nonincreasing, at least 1 and identically 1 on $[t,S]$. In particular for $z\le u<S$,
$$
 \frac{Y(u)}{Y(z)}\le\frac{\bar Y(u)}{\bar Y(z)},\qquad
 Y(z)/\bar Y(z)=\exp\!\int_z^S(1/P_0-1/P)\ge1.
 \tag{1}
$$
As always the difference in the common terminal interval is zero. Extend $\bar x$ constantly below 1 to zero, and by 1 beyond $S$. Set $\bar r(z)=\int_0^z\bar x$, $\bar F(\bar r(z))=1/\bar x(z)$, $\bar F=0$ below zero. This is a CDF with $\bar E(\bar r(z))=z$, high value $\bar H=\bar r(S)$, upper cost at most $\bar r(t)<\bar H$, mean $\bar m=\bar H-S\le A$ since $r(1)\ge x(1)$ and $\bar x\le x$. Write $\Delta=A-\bar m=H-\bar H\ge0$. Its high profit equals $P(z)$ above 1 and $P(1)+1-z$ below, so under this projected seller all relevant types post while open. If $\bar m=0$, then $\bar x=1$, $G=0$, and the original high loss at every level above 1 is zero, impossible.

## 2. A common reserve comparison using an artificial signed pad

Write $p=P(1)>0$ and put
$$
 D(z)=\frac1z-\frac{\bar x(z)}{z^2}\int_1^z\frac{ds}{\bar x(s)},\qquad
 J_{\rm bar}=\int_1^S G(z)D(z)\,dz .
$$
In this note $D$ uses the **projected** curve. In particular $1/z^2\le D\le1/z$. For a low level $u$ with $1\le u\le t$, the projected gains at an open reserve level $z<u$ are
$$
 \bar k(z,u)= z+P(z)K(z,u),\qquad K(z,u)=1-\bar Y(u)/\bar Y(z).
$$
At $z\ge u$ they are zero. The integral of these gains against $D(z)\,dz$ on $[1,t)$ is exactly $u-1$: its derivative in $u$ is $uD(u)+\bar x(u)\int_1^u D(z)/\bar x(z)\,dz=1$ a.e., and it vanishes at $u=1$. This derivative is justified by writing the open profit as $(\bar r(u)-\bar r(z))/\bar x(z)$ and using absolute continuity and Fubini. Thus under the **signed** reserve law
$$
 \gamma D(z)\,dz\text{ on }[1,t),\qquad
 1-\gamma\int_1^t D(z)\,dz\text{ at }t,
$$
its loss is $u-\gamma(u-1)=\lambda(A+u)$, using the *original* mean $A$ here. The projected high loss is $\gamma J_{\rm bar}$ since $G=0$ from $t$ onwards. This comparison deliberately uses no claim of probability feasibility for the signed law.

At the original reserve $r(t)=T$ the original aggregate loss equals $\lambda$ times the original aggregate benchmark. Thus even if the pad is negative, the averaged original loss under these same **levels** is at least this target, since the density is nonnegative. Let $B_*(z)$ denote original minus projected aggregate realized gains at reserve levels $r(z),\bar r(z)$ respectively, assigning each original buyer level $u$ the projected value $\bar r(u)$. First-best **gains** are identical level by level, so original minus projected loss equals $-B_*$. At $t$ both models have realized gains $S$, with all lows shut down. Subtracting gives
$$
 J_{\rm bar}-\int_1^t B_*(z)D(z)\,dz\ \ge\ H/A=1+S/A .
 \tag{2}
$$
This sign matters: the high price jump helps the original mechanism and hurts the original adversary.

## 3. True high jump and all ordinary holes

At contacts $B_*(z)\ge0$. Indeed the high gains agree and a low of level $u>z$ has original gain at least $z+P_0(z)K(z,u)$ by (1), since the profit from posting is available and the actual bid gives seller surplus at least $z$. At a noncontact $z$ in a hole with right endpoint $d$ the original high earns exactly $d-z$ **more** gains than the projected high, and the low deficit $\bar k-k$ is at most $g(z)K(z,u)$ by the same argument. Shutdown at equality in both models contributes zero deficit.

If $a$ is a left contact of the hole and $p_a=P(a)$, put $Z_a=\int_{(a,t]}K(a,u)\,dQ(u)$. At original reserve level $a$ aggregate gains are at least $a+p_a+aQ((a,t])+p_aZ_a$, and never exceed $S$. Thus
$$
 Z_a\le G(a)/(a+p_a)=:\beta_a .
$$
Since $K(z,u)\le K(a,u)$ for $u>z\ge a$, $B_*(z)\ge(d-z)-\beta_a(z-a)$, using $g(z)\le z-a$. The final moment comparison of the level-space projection note §4 proves
$$
 \int_a^d B_*(z)D(z)\,dz>0.
 \tag{3}
$$
Specifically $\beta_a<1$, and if $D$ is not nonincreasing on that hole then $\beta_a<1/2$ and $D(z)/(z-a)$ is nonincreasing. The inequalities in §4 only use $A\le4.1$. This step applies to all countably many left-contact holes, even those adjacent to 1. Integrals of all the aggregate gains are bounded on this compact horizon.

## 4. The cost of not using the original mean, and no startup hole

There is an exact unconditional estimate
$$
 J_{\rm bar}\le H/A-\mu_*\Delta,\qquad
 \mu_*=\frac{1+G(1)/(1+p)}{A}.
 \tag{4}
$$
In fact the projected seller's canonical prefix is the posting density formula starting at $c=\bar m/A=1-\Delta/A>0$ rather than at 1, multiplied by $\gamma$, by the active ODE in the one-switch proof (also valid through the high value since all types post). Its actual high shade is no more than $\lambda\bar H$ by global feasibility. The new density divided by $\gamma$ is $c/z^2$ on $[c,1]$, where the projected high loss is $G(1)$, and above 1 it is $D(z)-(1-c)\bar x(z)/[\bar x(1)z^2]$. The increase in its integrated high loss divided by $\gamma$ over $J_{\rm bar}$ is therefore
$$
 (1-c)\left[G(1)-\int_1^S\frac{G(z)\bar x(z)}{\bar x(1)z^2}dz\right]
 \ge (1-c)\frac{G(1)}{1+p}.
$$
For the last bound use that $\bar x(z)/\bar x(1)\le1$, of integral $p$, so its integral against $1/z^2$ is at most the integral over $[1,1+p]$. Combining with $\bar H=H-\Delta$ gives (4).

In the absence of a startup hole at level 1, (2)–(4) force $\Delta=0$ and no ordinary holes. Equality $H=\bar H$, $x\ge\bar x$ on $[1,S]$ and $r(1)\ge x(1)\ge\bar x(1)$ imply equality a.e. of the inverse derivatives and equality at 1. Since $E(r(1))=1=r(1)F(r(1))$, monotonicity and right continuity force the original CDF to be identically $F(r(1))$ on $[0,r(1)]$. Thus the original seller is precisely the posting projection and the one-switch theorem applies. In particular, the remaining task is only to exclude $[1,d)$.

## 5. Bounds specific to the startup hole

Suppose $[1,d)$ is an actual hole, and parameterize it by
$$
 L=d-1>0,\quad k=G(1)/p,\quad q=P_0(1)>0,\quad r=p/q-1>0,\quad
 J=pk-L=S-d-p,\quad S=1+p(1+k).
$$
Here $r$ without an argument is a scalar, distinct from the inverse function $r(z)$. For $z=1+s$ with $0\le s<L$, let $h(s)=p(\exp((L-s)/p)-1)$. Since $P=p$ through $d$,
$$
 0<g(z)<p,\qquad g(z)\le p-q+s .
 \tag{5}
$$
For any low level $u>z$ its deficit is no more than
$$
 \min\{g(z)K(z,u),\, h(s)(1-K(z,u))\}.
 \tag{6}
$$
For $u\ge d$, using the feasible bid $r(d)$ at original prices gives original profit at least $p[1-\bar Y(u)/\bar Y(d)]$ by (1); seller surplus is at least $z$ at the actual bid. Subtract from the projected profit and use $\bar Y(z)/\bar Y(d)=\exp((L-s)/p)$. For $u<d$ the second bound holds as well since $K(z,u)\le1-\exp(-(L-s)/p)$ and $g\le p$.

Taking original reserve levels up to 1 **from below**, every low in $Q$ is open, even an atom at level 1. The high earns at least $d+p$ in the limit since 1 is a strict noncontact and thus an interior point of the original physical-price hole extending to the left of this positive activation level. This extension follows from upper semicontinuity of the price profit and a strict gap to the feasible later maximum. Every low earns at least its profit from posting plus seller surplus. The left limit of its acceptance at $r(1)$ could be smaller than $F(r(1))$ if there is a seller atom there. To avoid any assumption at this endpoint, use as the feasible comparison **bid $r(1)$ itself**, with surplus instead bounded below by the actual reserve level tending to 1. Thus each low earns in the limit inferior at least $1+qK(1,u)$, including equality. Consequently
$$
 b+q\int K(1,u)\,dQ(u)\le J.
$$
For $u>z$ one has $K(1,u)\ge K(z,u)$. The maximum of
$\min(gK,h(1-K))/(1+qK)$ over $0\le K\le1$ occurs at $K=h/(g+h)$ and equals $hg/[g+(1+q)h]$. Integrating (6) gives
$$
 -B_*(1+s)\le \frac{J h(s) g(1+s)}{g(1+s)+(1+q)h(s)}-(L-s).
 \tag{7}
$$

The projected density here is explicit:
$$
 D(1+s)=\frac{1+s-p(1-e^{-s/p})}{(1+s)^2}.
 \tag{8}
$$
Indeed $\bar x(1+s)=\bar x(1)e^{-s/p}$. Furthermore $\bar Y(1)\ge p e^k$ by integrating through $S-p$, as in the level-space proof. By (1), $r(1)\ge x(1)=Y(1)/q$, and $\bar r(1)=\bar Y(1)/p$,
$$
 \Delta\ge e^k\left[r+(1+1/q)\int_0^L \frac{g(1+s)}{p-g(1+s)}\,ds\right].
 \tag{9}
$$
Explicitly $Y(1)/\bar Y(1)\ge\exp\int_0^L g/[p(p-g)]\,ds$, and apply $e^v\ge1+v$ in $H-\bar H\ge(1+1/q)Y(1)-(1+1/p)\bar Y(1)$. This does not assume the shape of the unfilled CDF inside the hole.

## 6. Domain and finite certificate interface

The high's actual loss at all original reserve levels starting at 1 through $t$ is at most $J$ by monotonicity. Its canonical average is $\lambda H$, so $J\ge H/(A+1)$. Also $H\ge(1+1/q)Y(1)\ge (1+p+r)e^k$. Thus with $A_+=4.05$,
$$
 (1+r)e^k + p(e^k-1-k)\le1+A_+,\qquad
 p(A_+ k-1)\ge(1+A_+)(1+L).
 \tag{10}
$$
For $1<S\le54$ it suffices to cover the rectangle
$$
 0.8\le p\le43,\quad 0.24\le k\le1.63,\quad
 0\le r\le4.1,\quad 0\le L\le20 .
$$
Indeed $e^k\le5.05$ gives $k<1.63$ by the Taylor sum through degree 6, and $k>1/4.05$. The second inequality gives $p\ge 5.05/(4.05\cdot1.63-1)>0.8$, while $1+p(1+k)\le54$ yields $p<43$. Also $r\le4.05$ and $L\le pk\le\sqrt{2p A_+}<20$ by $e^k-1-k\ge k^2/2$. Unneeded boundary points may be included in the checker.

On a given parameter box the following estimate is available:
$$
 J_{\rm bar}+\mu\Delta\le H/A+\varepsilon.
 \tag{11}
$$
It always holds with $\mu=(1+pk/(1+p))/4.05,\varepsilon=0$ by (4), or any smaller nonnegative $\mu$. The companion projected-dual proof supplies the additional options:

| $S$ | $\mu$ | $\varepsilon$ |
|---|---:|---:|
| $[20,24]$ | 0.60 | 0.03 |
| $[24,29]$ | 0.70 | 0.03 |
| $[29,30]$ | 0.80 | 0.01 |
| $[30,32]$ | 0.80 | 0 |
| $[32,36]$ | 0.90 | 0 |
| $[36,42]$ | 1.00 | 0 |
| $[42,48]$ | 1.15 | 0 |
| $[48,54]$ | 1.30 | 0 |

Equations (2), (3), (7), (9), (11) imply that the following quantity is nonnegative for **every** available choice of $(\mu,\varepsilon)$:
$$
 \boxed{\ \varepsilon-\mu e^k r+
 \int_0^L\left[
 D(1+s)\left(\frac{J h(s)g}{g+(1+q)h(s)}-(L-s)\right)
 -\mu e^k(1+1/q)\frac{g}{p-g}\right]ds\ \ge0 .\ }
 \tag{12}
$$
The [startup-verification note](STARTUP.md) and standalone integer checker prove instead that one available choice makes (12) strictly negative, uniformly in **all** measurable $0\le g<p$ with $g\le p-q+s$, for $r,L>0$ and (10). This excludes the startup hole for $S\le54$. With the separately certified large-$S$ exclusion and the conditional one-switch proof, these arguments reduce the unrestricted ratio to an attained minimum of the Bellam two-parameter family. This bridge itself does not certify the minimizer's numerical parameters or the last decimals, and depends on all the external lemmas and numerical certificates explicitly identified above.
