# Level-space projection and the full left-contact comparison

This note uses the normalized surplus coordinate of the one-parameter proof and a second projection, **not** the same as taking the profit envelope in the original price coordinate. Only the last startup-hole inequality remains outside this lemma.

Take a compact global one-high extremal seller with high value $H$ above the seller top. Put $\gamma=\Gamma,\lambda=1-\gamma,A=\gamma/\lambda$ and scale so $m=\mathbf E C=A$, hence at activation $E(\ell)=1$. By [Bellam v2](https://arxiv.org/html/2612.03036v2#S5), $A\le41/10$. Write $S=E(H)=H-A>1$. For $1\le z\le S$, let $r(z)$ be the inverse of $E$, set $x(z)=1/F(r(z))$, $Y(z)=H-r(z)=\int_z^Sx$, and
$$
 P_0(z)=Y(z)/x(z),\qquad P(z)=\max_{s\in[z,S]}P_0(s),\qquad G(z)=S-z-P(z).
$$
Then $x\ge1$ is nonincreasing and bounded on this prefix (the inverse is Lipschitz on positive compact level intervals). Also $P$ is nonincreasing and 1-Lipschitz since moving an offer from $s$ to $u\ge s$ costs at most $(\int_s^u x)/x(s)\le u-s$ in profit. $G$ is nonnegative and nonincreasing. The open set $P>P_0$ consists of holes with $P$ constant between contacts, possibly including an initial $[1,d)$. At a contact the high posts the reserve; inside a hole with right endpoint $d$ it bids level $d$. Put $\widetilde G(z)=S-d-P(z)$ there and $\widetilde G=G$ on contacts: this is the actual high loss, nonnegative and nonincreasing.

## 1. Projection to another actual seller

The interval from the upper seller cost through $H$ has $x=1$ and $P_0=P=S-z$. Starting in this terminal interval with $\bar Y=S-z$, solve $(\log\bar Y)'=-1/P$ backwards through $z=1$. Put $\bar x=\bar Y/P$. Since $(\log\bar x)'=-(1+P')/P\le0$ a.e., $\bar x$ is nonincreasing and at least 1. One has
$$
 \frac{Y(z)}{\bar Y(z)}
   =\exp\!\int_z^S (1/P_0-1/P)\,ds\ \ge1,\qquad
 \frac{x(z)}{\bar x(z)}=\frac{P(z)}{P_0(z)}\frac{Y(z)}{\bar Y(z)}\ge1.
$$
Here and below the integrand in the coincident terminal interval is zero. Extend $\bar x$ constantly down to $0$ and by 1 above $S$. Define $\bar r(z)=\int_0^z\bar x$ and $\bar F(\bar r(z))=1/\bar x(z)$, zero below 0. This is a CDF with positive zero atom and upper cost $\bar r(E(T))$ where $T$ is the old seller top, provided $\bar x>1$ arbitrarily near that level from below. Otherwise its top can be earlier, which causes no difficulty. In either case the upper cost is strictly below $\bar H=\bar r(S)$, and $\bar E(\bar r(z))=z$ by substitution. For $1\le z\le S$, $(\bar H-\bar r(z))\bar F(\bar r(z))=P(z)$; below 1 the high profit is $P(1)+1-z$. The projected high and every lower buyer therefore post whenever open. The new mean $\bar m=\bar H-S\le A$ since $r(1)\ge x(1)$. Shortening high value and benchmark is intentional, not a claim that the old upper endpoint survives.

## 2. Deterministic comparison via the reserve density

Use
$$
 R(z)=x(z)\int_1^z \frac{ds}{x(s)},\qquad
 D(z)=\frac{z-R(z)}{z^2}\ge\frac{1}{z^2}
$$
and the barred quantities from $\bar x$. The increasing (not necessarily probability) prefix of density $\gamma D$ in level coordinates, zero below 1, dominates the true canonical $N$ on this horizon. Indeed its integrated *reserve-posting* gains at a buyer level $s$ equal $\gamma(s-1)$ since
$$
 sD(s)+x(s)\int_1^s D(z)/x(z)\,dz=1
$$
a.e., by differentiating $s^{-1}\int_1^s1/x$. Actual gains weakly exceed reserve-posting gains, and the canonical update is monotone with running maximum. Hence $N$ is below this prefix by iteration (the prefix is a supersolution). Actual high shading is nonincreasing in reserve and the high is tight for the canonical prefix, so
$$
 \lambda H\le\gamma\int_1^S\widetilde G(z)D(z)\,dz .
$$
For the projected seller the density $\gamma\bar D$ starting at 1 is dominated by its own canonical law: whenever $\bar m>0$, the actual activation is $\bar m/A\le1$, and the posting raw equation gives density
$$
 \gamma\left(\frac1z-\frac{\bar x(z)}{z^2}\int_{\bar m/A}^z\frac{ds}{\bar x(s)}\right).
$$
This density is **smaller** above 1, so dominance must be interpreted cumulatively. Explicitly on $[1,S]$ the raw active equality for the projected canonical prefix minus that for the artificial prefix of density $\gamma\bar D$ is, after multiplying by the corresponding gain denominator,
$$
 z\,(N_{\rm can}(z)-N_{\rm art}(z))
 =\lambda(A-\bar m)+
 \int_{c<\bar r(z)}(\bar r(z)-c)(N_{\rm can}(\bar E(c))-N_{\rm art}(\bar E(c)))\,d\bar F(c).
$$
Both prefixes here are written as functions of level, and the artificial one is zero before level 1. Applying the positive-kernel contraction on $[1,S]$ to the difference, or iterating its negative part with norm at most $1-1/S$, gives cumulative dominance. Since $\gamma\bar D$ integrates actual projected high shade on levels at least 1 and global feasibility applies to the new seller,
$$
 \gamma\int_1^S G(z)\bar D(z)\,dz\le\lambda\bar H.
 \tag{1}
$$
The case $\bar m=0$ would force $\bar x=1$ and $G=0$, so $\widetilde G=0$, contradicting binding. Thus all comparisons concern positive means.

## 3. Exact coefficient with no derivative of $x$

Put $g=P-P_0$, $h=Y\int_1^z1/x=P_0 R$ and $\bar h=\bar Y\int_1^z1/\bar x=P\bar R$. They are absolutely continuous with $h'=P_0-h/P_0$ and the corresponding barred equation. With $\Delta=\bar h-h$,
$$
 \Delta'=g(1+\bar R/P_0)-\Delta/P_0,\qquad
 R-\bar R=(-\Delta+g\bar R)/P_0.
$$
Solving the first equation by the integrating factor $1/Y$ and using Fubini gives
$$
 \int_1^S\widetilde G(D-\bar D)\,dz
 =\int_1^S g(z)\left[K_x(z)+\frac{\bar R(z)}{P_0(z)}
       \left(K_x(z)-\frac{\widetilde G(z)}{z^2}\right)\right]dz,
 \quad
 K_x(z)=\frac{1}{Y(z)}\int_z^S\frac{\widetilde G(u)x(u)}{u^2}\,du .
$$
The equality concerns ordinary integrals; there are no endpoint terms at seller atoms. Both $g$ and $\widetilde G$ vanish near $S$, so singular terminal expressions can simply be omitted. Since $\widetilde G$ is nonincreasing and $x(u)\le x(z)$ for $u\ge z$, putting the entire available mass $Y(z)=P_0(z)x(z)$ at density $x(z)$ on $[z,z+P_0(z)]$ maximizes the integral against $u^{-2}$. This gives $K_x(z)\le\widetilde G(z)/[z(z+P_0(z))]$, whence
$$
 \int_1^S(\widetilde G D-G\bar D)\,dz
 \le\sum_{I=(a,d)}\int_a^d
 \left[\frac{g(z)\widetilde G(z)}{z+P_0(z)}-(d-z)\right]\bar D(z)\,dz .
 \tag{2}
$$
Include $[1,d)$ with $a=1$ if present. The sums split across disjoint components; the bounded coefficients and positive density on this compact active horizon justify the splitting.

## 4. Every left-contact term is strictly negative

For a genuine contact $a$, put $p=P(a)>0$. As $x$ is nonincreasing,
$$
 P_0(z)\ge P_0(a)-(z-a),\qquad g(z)\le z-a,\quad z+P_0(z)\ge a+p .
$$
The scalar budget inequality
$$
 (a+p)\exp(G(a)/p)\le S+A
 \tag{3}
$$
follows by $Y'/Y=-1/P_0\le-1/p$ after $a$, $Y(S-p)\ge p$, and $r(a)\ge ax(a)\ge aY(a)/p$. Define $\beta=G(a)/(a+p)$. Thus each left-contact integrand in (2) is bounded above by $[\beta(z-a)-(d-z)]\bar D(z)$.

Always $\beta<1$. Otherwise since $S=a+p+G(a)$, (3) and monotonicity in $G(a)$ imply for $r=p/a$
$$
 A\ge(a+p)(e^{1+1/r}-2)
 \ge(1+r)(1+4r+r^2)/(2r^2)>41/10,
$$
where the last strict inequality follows from $r(r^2-16r/5+5)+1>0$. If $a^2-a>2p$, then $a>1+2r$ and in fact $\beta<1/2$: otherwise
$$
 A\ge (a+p)(e^{(1+1/r)/2}-3/2)
   \ge (1+2r)(1+r)(r^2+6r+1)/(8r^2)>41/10
$$
using $2r^4+r(15r^2-59r/5+9)+1>0$. Both estimates use only $e^u\ge1+u+u^2/2$.

On $[a,d]$ let $y=z/p$ and $M(y)=p\bar D(z)$. Since $\bar x'/\bar x=-1/p$ there, $\bar R'=1-\bar R/p$ a.e. and
$$
 M(y)=(y-1+c e^{-y})/y^2,\qquad M'(y)=(2-y-c e^{-y}(y+2))/y^3
$$
for a constant $c$. The sign of $M'$ is initially positive then negative, or constant in sign, since $(2-y)e^y/(2+y)$ decreases strictly. If $a^2-a\le2p$, differentiating $\bar D$ at $a+$ gives $\bar D'(a+)=\bar R(a)/(pa^2)-2\bar D(a)/a\le0$ because $\bar R(a)\le a-1$ and $\bar D(a)\ge1/a^2$. Thus $\bar D$ is nonincreasing, and reflection about the midpoint gives $\int(z-a)\bar D\le\int(d-z)\bar D$. With $\beta<1$ this proves strict negativity.

In all other cases $\bar D(z)/(z-a)$ is nonincreasing: while $M'>0$, the numerator of $M'$ has derivative $-1+c e^{-y}(y+1)<-y^2/(y+2)<0$, so $M$ is concave there; its positive value at $a/p$ implies the asserted ratio monotonicity. It persists trivially when $M'\le0$. Therefore the mean of $z-a$ under density proportional to $\bar D$ is at most the mean under density proportional to $z-a$, namely $2(d-a)/3$ (oppositely ordered covariance, or integrate the pairwise difference). Hence $\int(z-a)\bar D\le2\int(d-z)\bar D$, and $\beta<1/2$ again suffices.

**Algebra check:** in the first exponential estimate, $e^{1+1/r}-2\ge(1+4r+r^2)/(2r^2)$ by direct expansion; the second estimate is as displayed.

Consequently any noncontact at or above the active level requires a startup hole containing level 1. In the absence of such a startup hole (1)–(2) also force $\bar H=H$, hence equality in $r(1)\ge x(1)$ and in $x\ge\bar x$ a.e.; the original CDF is then identical to the posting projection. For a startup hole the sole outstanding term in (2) must pay at least $(H-\bar H)/A$, even before using the benefit of earlier activation. ∎
