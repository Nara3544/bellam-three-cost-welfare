# Approximating an extremal seller with $k$ costs: an $O(1/k)$ upper bound

**Theorem.** In Bellam's true-welfare problem,
$$
                     0\le\gamma_k-\Gamma=O(1/k)
$$
for the worst best-reserve guarantees with at most $k$ seller costs and with unrestricted seller distributions. Together with the [separate matching lower estimate](RATE.md) this proves $\gamma_k-\Gamma=\Theta(1/k)$. The result concerns approximation of the *optimal guarantee*, not a uniform same-mean approximation of every seller by this method. The proof gives an explicit rate constant in terms of a fixed unrestricted minimizing pair. No conjectured formula for that pair is assumed.

The main ingredient is a seller discretization that protects **all suffixes of the offer menu**. Uniform CDF approximation alone does not control large bid switches at profit ties. The approximating step prices need not equal either the conditional means or the grid endpoints. They are chosen in reverse order to preserve each price group's crossing against all subsequent groups.

## 1. Normalize the extremizer

Use [ATTAINMENT](ATTAINMENT.md) and [SUPPORT](SUPPORT.md), including the optional lower gap in §3, to choose a true minimizing independent pair, with adverse buyer ties, scaled to $0\le V\le1$ and $0\le C\le T<1$, with $a=F(0)>0$ for seller CDF $F$. The benchmark $D=\mathbb E\max(C,V)>0$, and every deterministic reserve produces expected welfare at most $\Gamma D$. We work under adverse ties (least acceptance, including opt-out at zero profit). Infimum values transfer to other measurable profit-maximizing rules by downward buyer perturbation.

The approximation below in fact works for **any** such normalized pair with a positive zero-cost atom. Fix an integer $n\ge1$ and write $h=1/n$.

## 2. Group prices by both location and acceptance

Take as breakpoints the points of $\{0,h,2h,\ldots,1\}$ lying strictly below $T$, the point $T$, and the generalized quantiles $\inf\{r\in[0,T]:F(r)\ge jh\}$ for $1\le j<n$. Remove repetitions and order them as
$$
                   0=x_1<\cdots <x_d=T,\qquad d\le2n .
$$
Write $I_i=[x_i,x_{i+1})$ for $i<d$ and $I_d=\{T\}$; for upper-end notation set $x_{d+1}=T$. On each group define $y_i=\sup_{p\in I_i}F(p)$ and let $y_0=0$. Thus $y_d=1$, $y_i=F(x_{i+1}-)$ for $i<d$, and
$$
 x_{i+1}-x_i\le h,\qquad a\le F(p)\le y_i,\qquad y_i-F(p)\le h\quad(p\in I_i).
$$
Indeed if the difference between $y_i$ and $F(x_i)$ exceeded $h$, some level $jh$ strictly between would have its first crossing strictly inside $I_i$ by right continuity and monotonicity; this is impossible. The original seller mass in $I_i$ is $y_i-y_{i-1}$, also for the final singleton.

## 3. Backward choice of representative prices

For $v\in[0,1]$ define
$$
 M_i(v)=\sup_{p\in I_i}(v-p)F(p),\qquad
 B_i(v)=\max_{j\ge i}M_j(v).
$$
These suffix functions are bid-only envelopes, **not** truncated at zero. In particular an envelope is allowed to be negative below its smallest available price. Neither nonattainment in a half-open group nor negative bids affect the following algebra. For $i<d$, $M_i-B_{i+1}$ is continuous and nonincreasing: all slopes of group $i$ are at most $y_i$, and all later slopes are at least $y_i$. At $v=x_{i+1}$ the group strictly beats the suffix since the bid $x_i$ earns positive profit by $F(x_i)\ge a>0$ and no later price does. Hence there is a last crossing
$$
           t_i=\max\{v\in[0,1]:M_i(v)\ge B_{i+1}(v)\}\ge x_{i+1}.
$$
If $t_i<1$ the two values are equal there. Put $t_d=1$.

We construct lines $\ell_i(v)=y_i(v-c_i)$ and suffixes $\widehat B_i(v)=\max_{j\ge i}\ell_j(v)$ from $d$ down to 1. Specify $c_i$ by
$$
  \ell_i(t_i)=
    \begin{cases}
       M_i(1),&t_i=1,\\
       \widehat B_{i+1}(t_i),&t_i<1.
    \end{cases}
$$
All slopes $y_i$ are positive. Backward induction gives
$$
 0\le B_i(v)-\widehat B_i(v)\le h(1-v),\qquad
 \widehat B_i(v)=\ell_i(v)\quad(0\le v\le t_i).
 \tag{1}
$$
Indeed the claim is exact for $d$. At $t_i$, the deficit $M_i(t_i)-\ell_i(t_i)$ lies between 0 and $h(1-t_i)$, and $\ell_i(t_i)$ dominates every later line by construction or the inductive estimate at 1. For $v\le t_i$ that dominance persists by slope ordering, $B_i(v)=M_i(v)$, and
$$
 0\le M_i(v)-\ell_i(v)
 \le M_i(t_i)-\ell_i(t_i)+h(t_i-v)
$$
since the group slopes are in $[y_i-h,y_i]$. For $v>t_i$ both maxima equal their later suffixes: a later line tying at $t_i$ has slope at least $y_i$. This proves (1). In particular
$$
     \ell_i(u)>\ell_j(u)\quad
     (u<t_i,\ j>i,\ y_j>y_i).
 \tag{2}
$$

From $t_i\ge x_{i+1}$ and the definition of $y_i$ we have
$$
 y_i(t_i-x_{i+1})\le M_i(t_i)\le y_i(t_i-x_i).
$$
Together with (1) this implies
$$
       x_i\le c_i\le x_{i+1}+h/a .
 \tag{3}
$$
The price $c_d$ equals $T$. To implement a nondecreasing price list put
$$
                z_i=\min_{j\ge i} c_j .
$$
These prices are nondecreasing, satisfy $x_i\le z_i\le c_i$, and are at most $T$. Map every true seller cost in $I_i$ to $z_i$. The resulting seller $C'$ has at most $2n$ values with masses $y_i-y_{i-1}$ (merge coincident prices). The coupling gives
$$
       |C'-C|\le\delta:=h+h/a .
 \tag{4}
$$
We do not assume that the original line list itself is an implementable CDF. The next comparison explains why suffix minimization is safe.

## 4. All-reserve comparison, including ties

Use the new buyer $u=(v-h)^+$. For any reserve $R\le T$ in the approximating instance, compare to the old reserve $R'$ equal to the smallest breakpoint at least $R$. Thus $R\le R'\le R+h$. For $R>T$ use $R'=R$. We claim that the new accepted probability is at most the old adverse accepted probability plus $h$.

If $R>T$ the old offer is full trade whenever $v>R$, and otherwise the lowered buyer opts out. If $R\le T$ and $v\le R'$, then $u\le R$ and the new adverse choice is opt-out. From now on $v>R'$: the old profit is strictly positive since $F(R')\ge a$. An old adverse price $p\in[R',T]$ exists by upper semicontinuity of the positive-profit maximum. Take $i$ with $p\in I_i$. Then $x_i\ge R'$ and $v\le t_i$ since group $i$ beats or ties every later group. Also $u<v$, so $u<t_i$.

If the new optimizer were to trade with probability strictly above $y_i$, it would have positive profit and include all masses through some largest index $j>i$ with $z_j$ no larger than its bid and $y_j>y_i$. Choose $l\ge j$ realizing $z_j=c_l$. Then $y_l\ge y_j$ and its best possible realized profit is bounded by
$$
                  (u-z_j)y_j\le (u-c_l)y_l
                  =\ell_l(u)<\ell_i(u)
$$
by (2). But the new buyer may bid $c_i\ge x_i\ge R$, and its acceptance is at least $y_i$ since $z_j\le c_i$ for every $j\le i$. If $\ell_i(u)>0$, this bid earns at least $\ell_i(u)$; if $\ell_i(u)\le0$ the preceding strict inequality already contradicts positive profit. Thus trade probability is at most $y_i\le F(p)+h$. This handles repeated slopes, merged prices, a reserve strictly between prices, and adverse ties to opt-out, without a claim that the new chosen bid is a particular representative.

## 5. From acceptance to the value

Under the monotone coupling of (4), old and new trade sets at a fixed buyer type are prefixes of the same seller ranks. The set newly trading has probability at most $h$ by §4. On that set the new welfare is bounded by 1. On the remainder, welfare increases by at most $\delta$: on retained trades the buyer value weakly drops, on joint nontrades use (4), and when an old trade disappears the new retained cost is at most $C+\delta\le v+\delta$. This uses independence of the new buyer and seller, since each is obtained by a map of its own original type.

Therefore at every new reserve its expected welfare is at most the old welfare at $R'$ plus $\delta+h$, at most $\Gamma D+\delta+h$. First best is at least $D-\delta$, since the maximum of seller and buyer values changes by at most $\max(\delta,h)=\delta$ under the two couplings. For $D>\delta$,
$$
    0\le \gamma_{2n}-\Gamma
       \le \frac{\Gamma D+\delta+h}{D-\delta}-\Gamma
       \le \frac{2\delta+h}{D-\delta}.
$$
Taking $n=\lfloor k/2\rfloor$ and using $\gamma_k\le\gamma_{2n}$ proves the claimed upper order. The only fixed constants used are the strictly positive original $a,D$ and the chosen normalization of the compact pair. In particular there is no exchange of an approximation limit with a supremum over reserves, and no smoothness of the original buyer or seller distribution is needed.
