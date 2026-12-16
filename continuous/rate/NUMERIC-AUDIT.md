# Independent numerical audit: leading coefficient

**Verdict.** Both interval replays give $0.14064679549108666<C<0.14064679549108667$. This audit checks the quadrature and its evaluation, conditional on the physical formula and the published minimizing-parameter enclosures. It does not audit the unrestricted lower bound, replace the proof of the limit, or provide a finite-$k$ error bar.

## Inputs and primary replay

I compared the input rational cells to [FAMILY.md](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c41047d85a62ae34c12cb64a97d7526ecd357f14/continuous/global/FAMILY.md) and reran its [standalone verifier](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c41047d85a62ae34c12cb64a97d7526ecd357f14/continuous/global/verify_family.py) with SHA-256 `0a7ac640ca8645655533c628594883b8ead55dc300a0dd5656514ff6a7214f1c`. It passed, returning the original Hessian bounds 71 and 251 and counts 1, 232, 1375, 1468 with maximum depth 19. Both replays take $H,a$ with widths $10^{-21}$ and $g$ with width $10^{-50}$, using $a=w$ in FAMILY. The three closed input boxes contain the exact jointly minimizing parameters; their dependence need not be modeled.

Running `python3 -I verify_coefficient.py`, SHA-256 `ebb66968d04803d7fdc9000ee36bfdde9fb20d80945ec067859dbbdecf1c2e0d`, with assertions enabled gave the following integer endpoints (all divided by $10^{50}$):
```text
W(b):        [365442082791347815578776479999129428540005392058931,365442082791347815600507611414073607505634757904626]
Integral:    [94852660921938129778563916596207957190356907661256,94852660921938130057899278102208431933675179565285]
Coefficient: [14064679549108666820758085393008442227941940310429,14064679549108666904091648951654542146881482163264]
```

To check the substitution independently, let $r$ denote physical price, $d=H-r$, $L=H-1$, $t=E(r)/L$, $\sigma=1+h$, and $\mu$ the mean in original monetary units. On $[a,1]$, $E'=F=L/d$, $dt/dr=1/d$, $f=L/d^2$. Write $M=\delta_H+Q$, $W=1+Q((r,1])$, $w=\int (v-r)^+dM(v)$, $Z_2=\int ((v-r)^+)^2dM(v)$, $Z=w/d$, $V=Z_2/d^2$. The physical density $dQ/dr=wf/E$ becomes $Z/t$ in $t$. In the new variable,
$$
 W_t=-Z/t,\qquad Z_t=Z-W,\qquad V_t=2(V-Z).
$$
Thus $(Z+tW)_t=0$, with terminal data $W=Z=V=1$, so $Z=\sigma-tW$. For the posting prefix, write $K=dN_r$ meaning $d$ times the price derivative of $N$. Then $(E^2N_r)_r=gEf$ implies $(t^2K)_t+t^2K=gt$. The initial value is $b^2K(b)=(1-g)\mu/L$ by the flat interval: $N(r)=g-(1-g)\mu/(pr)$ there on its active part, with $p=F(a)$. Hence $t^2K=g(t-1)+U$, $U_t=-U$, with the stated terminal value. Above price 1 the product $E^2N_r$ is constant, so $N(H)=1$ gives $N(1)=1-hK(h)/\sigma$. For $D$ of the physical formula, $D_t=(N-g)Z/t$, so $P=WN+D$ satisfies $P_t=WK-gZ/t$. These are exactly the propagated equations. Since $J=P-ZK$, the nonnegative physical integrand transforms as
$$
 \sqrt{f(J+2N_rZ_2/d)}\,dr
 =\sqrt{L}\sqrt{P+(2V-Z)K}\,dt.
$$
The normalized denominator uses $g B=H+\mu (W(b)-1)=L\sigma+\mu W(b)$, not $B$ itself. The factor $L$ cancels after squaring. No high-atom contribution is lost, in particular $V(h)=1$.

All grid arithmetic rounds outwards, including negative products, positive divisors and the positive square root. The log tail after exponent 119 is below $3\cdot 3^{-121}<10^{-50}$; the precision-grid tail allowance is added after doubling. In the primary replay $W$ decreases forward with $0<Z\le\sigma$, $U$ grows backward at most by $1/(1-\delta)$, $V$ backward lies in the convex hull of its start and the step's $Z$ range, and the remaining $P$ inclusion follows by integrating its enclosed derivative. The whole-step radicand is checked strictly positive by the square-root routine. Each coefficient of index 16 is recomputed at the **whole-step** boxes, not copied from a point. The resulting Horner enclosure uses degrees 0 through 15 and the degree-16 Lagrange remainder; this applies also to the last antiderivative, whose coefficient uses degree 15 of the positive root. The sign in subtracting its backward increment is correct. The first scalar pass for $W(b)$ uses the same remainder principle.

## Separate physical-price replay

Run `python3 -I verify_physical.py` (Python 3.10+, no packages), SHA-256 `64fce85679bb0fc1a84d3a1f3ac46b40cb82f5562de76832d5715b79c1ec0fa7`. This second program does not use the normalized Taylor system, the transformed log coordinate as integration variable, or the flat-loss formula for $B$. My replay gave:
```text
Mass: [365442082791347815582315833,365442082791347815596968240]/10^26
Benchmark: [358173560202990953226749480,358173560202990953237579725]/10^26
Physical integral: [100375259374194881778903026,100375259374194881788907884]/10^26
Coefficient: [14064679549108666860803504,14064679549108666864032565]/10^26
```
The printed endpoints are rounded outwards. The assertions compare against the requested strict bounds at full precision; these narrower printed endpoints are diagnostic.

Derivation: set $u=1-r$ increasing from 0 to $1-a$, so $d=L+u$. Write $E_1=ap+L\log((H-a)/L)$, $\mu=1-E_1$. Let $M_0=E^2N_r$, with the subscript just naming a function and not a buyer measure. Its initial value at $u=0$ is
$$
 M_0(0)=(1-g)\mu p+g(E_1-ap^2-L(1-p)).
$$
Indeed $E(a)^2N_r(a)=(1-g)\mu p$ and $\int_a^1 E f = E_1-ap^2-\int_a^1F^2$, where $\int_a^1 F^2=L(1-p)$. The activation falls before $a$ by the explicit check $g ap>(1-g)\mu$. Therefore $N(1)=1-M_0(0)(1/E_1-1/(E_1+L))$ in price notation. Take $E,w,W,Z_2$ initially $E_1,L,1,L^2$, respectively. With $q=wf/E$ and $n=M_0/E^2$, the direct $u$ system is
$$
 \dot E=-F,\quad \dot w=W,\quad \dot W=q,\quad \dot Z_2=2w,
 \qquad \dot M_0=-gEf,\quad \dot N=-n,\quad \dot D=(g-N)q.
$$
At $u=0$, $D=(1-g)(W(1-a)-1)$ using the final total mass in $u$ notation; it is initialized by an independent pass over the first three equations. The benchmark accumulator starts at $H$ for the unit high atom, and the integral accumulator at zero. They satisfy
$$
 \dot B_{\rm acc}=(\mu+E)q,\qquad
 \dot I_{\rm acc}=\sqrt{ f\,[WN+D+n(2Z_2/d-w)] }.
$$
Consequently the result is $I_{\rm acc}^2/(2 B_{\rm acc})$ at $u=1-a$. These two last derivatives are evaluated directly; the numerical ratio does not use a transformed denominator or a known value for the target coefficient.

The implementation uses signed integers on a $2^{-192}$ grid. Multiplication and division enclose all corner products or quotients with division rounded down and up; denominators are positive. The integer square root encloses the positive branch. The logarithm uses $y=(x-1)/x<1/2$ and the identity $\log x=\sum_{i\ge1} y^i/i$; its tail after 210 terms is less than $2^{-210}$, within the final added tick. The 320-step ODE scheme uses an independently checked tube in each step. With $X$ the starting state box, trial box $Y$, step $\Delta$, and vector field $R$, it tests
$$
 X+[0,\Delta] R([u_0,u_0+\Delta],Y)\subset{\rm int}(Y)
$$
coordinatewise with interval enclosures. Radii suggested by the starting derivative are only guesses; the checked inclusion is essential. By the first-exit argument a trajectory cannot leave the box, because integration up to the first boundary hit would place it strictly inside. The vector field is smooth on the tube by strict divisor and radicand checks. Degrees 0 through 16 come from the initial state, while degree 17 is recomputed on the entire validated tube, giving a Lagrange remainder for every component. The basis uses normalized derivatives, products by coefficient convolution, inverse series by coefficient matching, and square-root coefficients from the identity that squaring the series yields the radicand. Thus neither truncation error nor domain entry is accepted from floating-point agreement. No discrepancy was found between the two replays.
