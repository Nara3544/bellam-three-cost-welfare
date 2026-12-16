# Small-support equality cases: two, three and four seller costs

**Dependencies.** The already certified true-welfare guarantees and their estimates in [PROOF](../../PROOF.md) for $k=3$ and [SHARP](../../four-cost/SHARP.md) for $k=4$, and [ADJACENT](../ADJACENT.md) for all cases. These arguments use no additional claims that a Bernstein polynomial is strictly positive on its boundary. Here $K=\gamma_k/(1-\gamma_k)$ for the respective seller cap, $N$ the continuous canonical prefix, $n=N/(1-\gamma_k)$, and $\ell$ its activation. Work with the adverse rule. The smallest cost of any attaining seller is zero by the strict translation improvement in [CONTACT §1](CONTACT.md); it has all $k$ costs by ADJACENT.

## 1. Two costs

Write the costs as $0,T$, the masses as $p,f=1-p$, mean $M=fT$. The unique positive cost has high cutoff
$$
 X(H)=H-(H-T)/p=(T-fH)/p
$$
when this quantity is positive, and zero otherwise. A tight high $H>T$ must satisfy $X(H)>\ell=M/(pK)$, since on $(0,T]$ the low prefix is $n(v)=[K-M/(pv)]^+$. The tightness equation is
$$
 f(H-T)K-H-\frac{fM(H-T)}{T-fH}=0.
$$
The left side is nonpositive over the interval $H>T,\ X(H)>\ell$ by the feasible canonical test. It is strictly concave since the second derivative of $(H-T)/(T-fH)$ is $2fpT/(T-fH)^3>0$. It cannot vanish at two different points there. Existence follows from ADJACENT §2. The balance proof of [UNIQUE-BUYER §§2–3](UNIQUE-BUYER.md) now applies with $a=b=X(H)$ instead of $b=c_{m-1}$. Indeed high profit at zero strictly exceeds that at $T$, the single high cutoff is $a$, and no low parent has a positive-cost child. The prefix is strictly increasing from $\ell$ through $a$. Thus the only worst buyer law, conditional on this seller, is supported at the two values $a,H$, with positive weights proportional to $f(H-T)/E(a)$ and 1, respectively.

## 2. Three costs

Use exactly the notation of PROOF §§1–5. Here $K<17/3$. Fix **any** tight high type. In §5 the case $v>h$ cannot be tight. If its low term vanishes there is no loss in the test. Otherwise replacing $c$ by $c'<c$ strictly decreases the mean and strictly increases the positive first term through both its coefficient and its low prefix; the second term cannot decrease. The resulting instance passes (9). This would make the original test strict.

Consider $1<v\le h$, and normalize this high to 1 as in §4. At a tight test choose $s$ attaining the running maximum for the second term, using the endpoint $d$ if it occurs in the first cost interval. If its positive part were zero the first term would be at most $b<1$ by (A). Hence $\psi>0$. The replacement $e\mapsto\beta+bs$ is **strictly** improving if it changes $e$, since the second term's positive coefficient increases and the prefix expression cannot decrease when $M$ falls. So $e=\beta+bs$ already.

In the inactive first-term branch with $n(w_s)=0$, the upper bound $K-\beta e/(bs)$ for $\psi$ is strict because $M=qd+\beta e>\beta e$ and $bs-qd\le bs$. In the other inactive branch the certificate $I_K$ is strictly positive: its $K$ coefficient is $-a(1-V)(1-z)\beta b V(1+2\alpha z)<0$ in this case, and the endpoint $17/3$ is strictly larger than $K$. Both inactive branches are impossible.

Thus the first term is active, with $0<y\le x<1$. In the direct leaves for $G_K$, the slack is strictly positive since the coefficient of $K$ in the displayed active score of PROOF §4 is strictly positive, all canceled factors are positive, and the check is at $17/3>K$. In a corner leaf, $G_K$ is nonincreasing along the segment in $t=y/x$ up to $1$. For fixed physical $\alpha,\beta,x$ it is **not constant**: viewing it as a polynomial in $y$, the coefficient of $y^3$ is
$$
 p\alpha\beta\,[K X+\alpha x+K\alpha X]>0 .
$$
If $t<1$ and the value vanished, monotonicity and the nonnegative corner value would make the polynomial constant on a nontrivial interval, impossible. Therefore $y=x$, i.e. $s=d$. This is precisely equality of the two positive-node profits, with the zero profit strictly greater since $x<1$. The first cutoff $X=1-x$ is active, so $\ell<X$, and the low prefix formula is strictly increasing through $d$, the penultimate cost. Both hypotheses of UNIQUE-BUYER follow.

## 3. Four costs

Use the local symbols of SHARP §§1–8, notably positive costs $c,d,e$, high profits $px,py,pz$ and $K<517/100$ strictly by the rational witness. Normalize **any** tight high to 1. The last high term is positive by monotonicity of the prefix and nested thresholds. In §3 the case $z>y,\ x\ge z$ is impossible: setting $d'=1-(1-a)(1-b)z<d$ raises the coefficient of the middle term strictly, and its original threshold agrees with that of the last term, hence has positive prefix. As in the cited proof this prefix cannot decrease. If $z>y,\ z>x$ all terms have the same positive prefix; the indicated alignment raises an earlier coefficient strictly, with no decrease in any prefix. Thus $z\le y$.

In §4 take any maximizing $u\in[c,J]$ for the positive last term. If $z'>z$, the last coefficient increases strictly and its prefix cannot decrease; the other terms cannot decrease. Indeed the lowered top cost stays above $J'\ge u$ and above the earlier thresholds, their affected recursions only see the reduced mean. Thus $z'=z$. In particular if $z<y$ then $u=J>d$; if $z=y$ then $J=d$ and $u\le d$.

All inactive branches have strict slack. In §6 the upper expression $Z$ is positive because it bounds the positive last term's prefix expression, and it strictly increases when evaluated at $517/100$ instead of $K$: the uncapped expression has the direct additive $K$ term and the other terms are nondecreasing. The coefficient $PVgr$ is positive. In §7 the lone last term likewise has a positive upper positive-part bound which strictly increases at $517/100$. The certified inequalities therefore exclude equality in both cases.

In the active bypass branch $y>x$, SHARP §7's direct late and early checks both have strict slack, by the explicit increasing dependence of the active score on $K$ and $K<517/100$. The alternative late corner check compares to the corner expression (8), which is **strictly** positive: there the term $by$ uses $K-M/(pX)$ rather than the larger $K-M/(pC)$ of (Diag), since $C=X+ay>X$, $M>0$ and $by>0$. Thus this branch too is impossible, regardless of whether the artificial corner obeys the original branch restrictions.

It remains to treat the active ordered case $x\ge y\ge z$. Two actual upper estimates in SHARP §5 are strict away from the diagonal:

- If $x>y$, then $s>c$. The envelope bound $V$ for $n(s)$ is strict. On $[c,s]$ its raw upper function $K+[Kat-M/p]/(c+t)$ is strictly increasing in $t=(v-c)/(1-a)$. At $v=s$ the positive coefficient $a(x-y)$ multiplies a low prefix strictly less than $K$ (because $M>0$), so the upper bound there is strict too. The maximum is attained, so no point of $[0,s]$ attains $V$. This gives strictness in either the late or early upper estimates, since the weight $pby$ is positive.
- If $z<y$, then $u=J>d$ is late. In (3), the positive coefficient $pb(y-z)$ uses $K+1$ as an upper bound, strictly above the true prefix by (4), since $ge>0$. Thus $Z$ is strict, and its weight $pgz$ is positive.

The certified upper bounds in §5 give score at most one in every subcase. Hence equality forces $x=y=z<1$, with the first threshold $X=1-x$ active. The positive-node high profits all coincide and are strictly below that at zero.

To obtain strict increase of the low prefix all the way to $d$, apply the ordered-early certificate also to this diagonal. It is valid here whether the chosen maximizing $u$ was less than $d$ or equal to $d$, since $J=d$ and the early comparison covers $u\le d$. A direct coarse-$Z$ sign leaf would have strict slack by evaluation at $517/100>K$ and the strictly positive dependence of the score upper bound on $K$. Thus the alternative inequality $T\ge aE_0$ must hold. The exact derivative in SHARP §5 is then strictly positive throughout $[c,d]$, because $T_t-aD_t$ is minimized at $d$ and $Ka>0$. It joins the strictly increasing low raw formula on $[\ell,c]$ continuously. Here $\ell<X$ by activity. Thus the canonical prefix strictly increases on $[\ell,d]$, as required.

## 4. Consequence

The conditional uniqueness argument gives precisely 2, 3, 5 distinct buyer values for each fixed attaining seller with respectively 2, 3, 4 costs. The same compactness and perturbation argument of [SHARP-BUYER-SUPPORT](SHARP-BUYER-SUPPORT.md) makes these the least support caps yielding the unrestricted infima for any well-defined tie rule. For two costs the only change in that argument is to use §1's uniqueness and size in place of the general conditional lemma. No numerical uniqueness of seller parameters is asserted.
