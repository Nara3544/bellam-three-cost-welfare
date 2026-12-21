# An effective quantitative adjacent seller-support gap

Let $\gamma_k$ be the adverse-tie guarantee with at most $k$ seller costs as in [the adjacent-support theorem](../ADJACENT.md), and $\Delta_k=\gamma_{k-1}-\gamma_k$ for $k\ge2$. The preceding theorem already established strict positivity. In contrast to [the separate asymptotic](../rate/MARGINAL.md) $\Delta_{k+1}=C/k^2+O(k^{-5/2})$, the following deliberately small bound is effective at every finite $k$:
$$
                    \boxed{\Delta_{k+1}\ \ge\ \frac{\Delta_k^3}{4\cdot11^4}\qquad(k\ge2).}                 \tag{1}
$$
It applies to all seller laws with finite support of the stated size, not just the equal-profit family. In particular $\Delta_k\ge e_k$ for the explicit recursion $e_2=1/11$, $e_{k+1}=e_k^3/(4\cdot11^4)$. Equivalently, for $k\ge2$, $e_k=11^{-3^{k-2}}(4\cdot11^4)^{-(3^{k-2}-1)/2}$. The same infima under other well-defined profit-maximizing tie conventions follow by [downward buyer perturbation](../../finite-support/THEOREM.md#attainment-and-arbitrary-ties); no attainment under those rules is asserted. Relative to the cited strictness result this gives an explicit finite-$k$ modulus, distinct from the cited asymptotic. This is not a literature priority claim and the resulting constants are not intended to approximate the true finite gaps.

## 1. Top-atom controls

By [ADJACENT §§1–2](../ADJACENT.md), there is an adverse extremizer at each finite support cap $k\ge2$, and it admits a finite canonical worst buyer consisting of one high value $H$ and low branches below the last shading cutoff. Divide all costs, values and reserves by $H$ to set the high value to $1$. The seller and buyer remain independent, and welfare ratios are unchanged. There are exactly $k$ seller atoms, the top at $T<1$, penultimate at $a$, and top mass $y\in(0,1)$; put $p=1-y$ and $d=T-a>0$. Let $q=\Pr(V=1)$ and $D=\mathbb E\max(C,V)>0$ for this **normalized probability** buyer law. Put $\lambda=1-\gamma_k$ and $g=\gamma_{k-1}$, so $\Delta_k=g-(1-\lambda)$. The two-cost example with equiprobable costs $0,2/3$ and independent equiprobable values $4/15,1$ has benchmark $11/15$ and optimal-reserve loss $1/15$ (see the exact replay below). Since $\gamma_1=1$ and support classes are nested, $\Delta_2\ge1/11$ and $\lambda\ge1/11$ for every $k\ge2$. [RATE §1](../RATE.md#1-uniform-facts-about-normalized-finite-extremizers) also gives
$$
 T\le1-\lambda,\qquad D\ge q\ge\lambda^2,\qquad 1-q\ge\lambda D .
$$
For completeness these bounds follow directly from the same argument. The first-best gain on the normalized high type is $1-M$ and a full trade offer at $T$ earns $1-T$ throughout its canonical mixed reserve support, so canonical high tightness gives $\lambda\le T-M\le T$. Removing the top atom by conditioning guarantees $\gamma_k q(1-T)\ge\lambda T$ in the original seller mass units: the available removed gain is at most $y q(1-T)$ and the removed benchmark is $y[T+q(1-T)]$, while no retained loss decreases (proof below). Thus $q\ge\lambda^2$ since $\gamma_k(1-T)\le1$, and $T\le1-\lambda$ since $q\le1$. Finally, the canonical reserve law assigns strictly positive mass to $T$, so the original worst buyer is tight at that reserve. At $R=T$ exactly the low buyers shut down, and their gain integral at $T$ is $\lambda D\le1-q$ since $E(v)\le1$.

**Top mass.** Conditioning away the top atom and working in the original units, loss on retained masses never falls: at old reserve $R$ lower bids keep exactly the same unnormalized profits, while bids at or above $T$ cannot gain any profit. If the old adverse optimum is a lower positive-profit bid, the smallest such optimizer persists. If it covers the top, retained loss was already zero; if the old optimum opts out, no formerly nonpositive profit can become positive. The removed mass contributes at most $yq(1-T)$ to raw loss because every low buyer is below $T$. The new benchmark in these units equals $D-y[T+q(1-T)]$ and is positive. Applying the shorter-support guarantee $g$ gives $\lambda D-yq(1-T)\le(1-g)(D-y[T+q(1-T)])$. In particular, because the benchmark is at most $D$,
$$
 \Delta_k D\le yq(1-T), \qquad y\ge\Delta_k
$$
because $q\le D$ and $1-T<1$. The remaining benchmark is positive because the high root and remaining seller masses are positive. The stronger extremal inequality used above follows by applying even the weaker guarantee $\gamma_k$ and using the exact deleted benchmark $y[T+q(1-T)]$ in the same comparison.

**Top spacing.** Form another shorter seller $C'$ by moving the top mass to $a$, and lower each buyer value to $u=(v-d/y)_+$. For every reserve and every original value $v$,
$$
 L_{C'}(R,u)\ \ge\ L_C(R,v)-d/y.                            \tag{2}
$$
To check this, if $u\le R$ the new buyer opts out, and every originally missed seller label has new available gain at least its old available gain minus $d/y$: costs only fall and $u\ge v-d/y$.

Otherwise $u>R$ and $u=v-d/y$. At an extremizer the least seller cost equals zero: subtracting a positive minimum and flooring shifted buyer values at zero preserves raw losses at corresponding reserves and strictly decreases the positive benchmark, a contradiction (reserves below the old least cost add only zero-profit bids). Hence the old buyer earns positive profit. If the old buyer trades fully, its old loss is zero.

If the old chosen partial price $r_0$ is below $a$, it has slope $s=F(r_0)<p$, with $R\le r_0<a<T$. Its profit after lowering the buyer is
$$
 (v-r_0)s-(d/y)s \ \ge\ v-T-(d/y)p = u-a.
$$
Here the old full bid at $T$ was feasible, and $s\le p$. When $u>a$, this unchanged lower bid blocks the new full-acceptance bid at $a$; in a tie it is favored under the adverse rule. When $u\le a$, the new full bid has no positive profit, so it cannot be chosen. For any two old lower candidates, subtract their affine buyer profits. The one with higher acceptance has larger slope, so decreasing $v$ to $u$ cannot make it newly beat the old chosen lower bid; a tie at equal acceptance has the same accepted set. Among unchanged lower candidates the least optimizing acceptance rank therefore cannot increase, so the entire old missed set stays missed, including both labels of costs $a,T$ now located at $a$. Pair seller labels directly: every one that stays missed has a new gain no less than the old gain minus $d/y$, since its cost only falls.

It remains to consider when the old partial bid accepts exactly $p$. The only missed label is then the old top; it may be newly accepted. If $v\le T$ its old gain was zero. If $v>T$ the old bid must have price at least $a$ and $R<T$; the full bid $T$ was feasible and $v-T\le p(v-a)$. Hence $y(v-T)\le p d$, so $(v-T)_+\le d/y$. This is the required labelwise bound even if the new top label trades. These cases establish (2) using the same $R$, including old ties. The shifted first-best benchmark decreases since both random types weakly decrease; it stays positive if any new cost or buyer value is positive. If it vanishes, the original high value was $1$ hence $d/y\ge1$, which already implies $d\ge y\Delta_kD$ since $\Delta_kD\le1$. Otherwise for an infimizing sequence of reserves in the smaller model, (2) gives $\lambda D-d/y\le(1-g)D'\le(1-g)D$, where $D'$ is the new benchmark. Both cases prove
$$
                         d\ \ge\ y\Delta_k D.               \tag{3}
$$


## 2. Controlled top split

Any old partial high optimum has price at most $b:=\max(0,1-(1-T)/p)$, since for $r>b$ the partial profit $(1-r)F(r)\le (1-r)p$ is strictly below $1-T$. In particular every low canonical witness value lies at most $b$, even if the actual last cutoff is smaller. Let
$$
 w=T-\max(a,b)=\min\{d, y(1-T)/p\}>0,\qquad t=T-w/2.
$$
The equality for $w$ holds also if $b=0$ because $a\ge0$; then $y(1-T)/p\ge T$. The new location $t$ is strictly above both $a$ and $b$. By (3), $d\ge y\Delta_k D$. Also $y(1-T)/p\ge y\lambda\ge y\Delta_k D$ since $\Delta_k\le\lambda$, $D\le1$. Thus $w\ge y\Delta_k D$.

Use [the top split from ADJACENT §3](../ADJACENT.md#3-split-the-last-seller-atom), independently of the merger in the preceding bound: put $z=(1-T)/(1-t)$ and transfer $z-p$ of the old top mass from $T$ to $t$. This is strictly between $0$ and $y$, because $t>b$ and $t<T$. The strict mean reduction $\delta=(z-p)(T-t)$ satisfies
$$
 z-p=\frac{y(1-T)-p(w/2)}{1-T+w/2}
 \ge \frac{y}{2}\frac{1-T}{1-t}.
$$
All old low buyers are below $t$, so their raw losses are unchanged at every reserve and their benchmarks decrease by $\delta$. The old high buyer's adverse optimal partial bid, when it exists, is at most $b<t$ and stays feasible and least optimal: new bids in the only changed interval $[t,T)$ earn at most the unchanged full trade profit $1-T$, ties with the old lower bid are broken adversely, and bids outside this interval have unchanged acceptance and profits. Other reserves originally either traded fully (zero loss) or shut down the high buyer (new potential gains weakly increase). Thus old total raw loss never decreases. For this fixed buyer the new first-best benchmark is $D-(1-q)\delta>0$. Its best-reserve welfare is at most $1-\lambda D/[D-(1-q)\delta]$, by the preceding pointwise comparison. Therefore
$$
 \Delta_{k+1}\ge\frac{\lambda(1-q)\delta}{D-(1-q)\delta}
             \ge\lambda^2\delta
             \ge\frac{\lambda^2 D(1-T)}{4(1-t)}y^2\Delta_k
             \ge\frac{\lambda^4}{4\gamma_k(1-t)}\Delta_k^3
             \ge\frac{\Delta_k^3}{4\cdot11^4}.
$$
The penultimate step uses $D\ge q\ge\lambda T/[\gamma_k(1-T)]$, $T\ge\lambda$, and $y\ge\Delta_k$, with only positive factors. For a fixed instance the effective spacing (3) and the split estimate retaining $y,w,\lambda,q,D$ are much stronger than the universal recurrence.

## Replay and scope

Run `python3 -B verify_adjacent_gap.py` with assertions enabled. Rational adverse bids and finite reserve-cell enumeration exercise 56 ordered seller profiles, 27,124 merge comparisons, and 18,956 split comparisons, including exact tie seams. The [independent audit](AUDIT.md) provides an additional monetary-price enumerator and distinguishes the analytic proof from finite regressions. The simple two-cost base example has exact loss level $1/11$ with independent equal-mass costs $0,2/3$ and buyers $4/15,1$; its direct enumerator exercises all cuts and inter-cut midpoints. The all-$k$ recurrence follows from the split inequality and the base bound by ordinary induction; the replay only supplements that proof. This does not compute any new exact $\gamma_k$ or determine effective $k$ thresholds for the separate asymptotics.
