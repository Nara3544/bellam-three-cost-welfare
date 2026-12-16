# Rigorous enclosure of the second-order finite-support coefficient

With the notation and hypotheses of [SECOND-ORDER](SECOND-ORDER.md), let $D_{\rm fix}=D_{\theta_*}$ denote (7) evaluated at the continuous minimizing pair **without** moving the parameters. Let $G_*=\tfrac12 b_*^\mathsf T\mathsf M^{-1} b_*$ be the gain certified in [DISPLACEMENT](DISPLACEMENT.md). The following are strict rational bounds:
$$
 \begin{aligned}
 -0.00679682025686730&<D_{\rm fix}<-0.00679682025686728,\\
 -0.0940431915397943&<D_{\rm fix}-G_*<-0.0940431915397941,\\
 \phantom{-}0.0466036039512924&<C+D_{\rm fix}-G_*<0.0466036039512926 .
 \end{aligned}
$$

**Consequence.** The second-order correction is negative when counting $n=k-1$ positive nodes but positive when counting all $k$ costs, including the zero cost. Thus for all sufficiently large $k$ the unrestricted-buyer guarantee with at most $k$ seller costs obeys the strict squeeze
$$
 \boxed{\displaystyle \Gamma+\frac Ck < \gamma_k < \Gamma+\frac C{k-1}.}
$$
Indeed apply the two strict signs to the two equivalent expansions in SECOND-ORDER (1); the smaller-order terms cannot reverse either strict sign eventually. There is no numerical claim on the smallest such $k$.

## Replay

Run in this directory with Python 3.10 or newer, assertions enabled, no third-party packages:

~~~sh
python3 verify_displacement.py
python3 verify_second_coefficient.py
~~~

The second program recomputes $C$, checks the frozen coefficient, then uses the first program's bound on $G_*$ to obtain the two optimized coefficients. Both use the exact parameter and $\Gamma$ boxes from [FAMILY](../global/FAMILY.md). The input numbers do not include a fitted coefficient or finite-$k$ data.

## 1. Two backward passes

Use the notation of [DISPLACEMENT](DISPLACEMENT.md) §1 and [SECOND-ORDER](SECOND-ORDER.md) §§2–3. Write $\ell=H-r$, $F=(H-1)/\ell$, $f=F/\ell$, $q_Q=wf/E$ and $q=\sqrt A$. Derivatives below are with respect to physical price $r$, not the orientation of the integration. The first pass from $1$ to $a$ finds $T(a)$ as in DISPLACEMENT. The second pass repeats the full physical system in that note without sensitivities, including $R=E^2 N'$ and $d_0=J-TN+wN'$, and adds
$$
 Z_3'=-3 Z_2,\quad Z_3(1)=(H-1)^3,\qquad
 V'=-f/q,\quad V(1)=0 .
$$
Consequently $\mu=I V(a)/2$ and $C=I^2/(2B)$, using the completed integrals $I,B$ at $a$. These passes use the true physical mass scale (the high atom has mass 1). For the next pass it is permissible to restart $E(a),T(a),R(a),N(a)$ using their exact endpoint formulas $ap,T(a),(1-g)mp,g-(1-g)m/(ap)$ with $p=F(0)$. The other states use their enclosing intervals from the second pass.

## 2. Forward pass and terminal contribution

Reintegrate $E,w,T,Z_2,Z_3,R,N,d_0$ forwards from $a$ to $1$. Use $P=f I/q$, $\omega=gP/E$. In addition to $\xi'=-P/2$ form four accumulators, all zero initially (as is $\xi$):
$$
 S'=Y f,\qquad A_1'=PN',\qquad A_2'=PN'/\ell,\qquad A_3'=A_2.
$$
For the continuous correction (4) of SECOND-ORDER integrate
$$
 \begin{aligned}
 Y(a)&=[C(E(a)+m)-(1-g)\mu]/E(a),\\
 E Y'&=-N'\xi-gP/2+A_1/2-2A_3+C F+S-FY.
 \end{aligned}
$$
These identities follow by evaluating (4) at $a$ and differentiating it inside the active interval. In particular the endpoint term $-PN/2$ from the integral in $U_1$ combines with $(g-N)\xi'$ to give $-gP/2$.

The high atom contributes zero to $\mathcal B_1$ because $\xi(H)=-\mu$. Its contribution to $\int\xi Y\,dM$ also vanishes: one has $Y(H)=0$ exactly. For instance, by the continuous adjoint, $E(H)Y(H)=\int U_1\,dM+CB$. The adjoint integral is $-I^2/2$ by substituting $U_1$, exchanging integrations and using the definition of $J$ and $A$:
$$
 \int U_1\,dM=-\frac12\int_a^1 P(s)
        \left[J(s)+\frac{2N'(s) Z_2(s)}{H-s}\right]ds
              =-\frac12 I^2.
$$
Here the $H$-atom in $(g-N)\xi$ cancels its own $-(1-g)\mu$ term. The program checks independently that the enclosure of
$$
 CH+\int_a^1\left[\ell Y f-\tfrac12 P(\ell N'+N)\right]dr
   = E(H)Y(H)
$$
contains zero, directly from (4) evaluated at $H$. This interval check is a consistency test, not the proof of exact cancellation.

## 3. Integrands and outward rounding

Integrate $(\xi+\mu)q_Q$ and $\xi Yq_Q$ for the two remaining buyer-density terms. The $\mathcal K_2$ integrand is used as written in SECOND-ORDER (6), including the oscillatory term. For equation (5), use
$$
 f'=2f/\ell,\quad N''=(g f-2F N')/E,\qquad
 J'=2 TN'-g q_Q-wN'',
$$
and $A=f(J+2N'Z_2/\ell)$, $Z_2'=-2w$. Collecting terms, the entire integrand for $\mathcal U_2$ equals
$$
 P d\left[
 \frac J{6\ell}-\frac{J'}{12}
 -\frac{N'Z_2}{2\ell^2}+\frac{N'w}{\ell}
 +\frac{N''}2\left(\frac{Z_3}{\ell^2}-\frac{Z_2}{\ell}\right)
 \right],\qquad d=I/q.
$$
Combine as in (6)–(7), with no optimization required inside the integrator.

The enclosures use the same signed $2^{-192}$ grid, series for logarithms, integer square-root bounds, strict Picard tubes and coefficient-matching Taylor rule justified in DISPLACEMENT §3. Here each of the three passes uses 320 equal physical-price steps with degree-16 polynomial part and degree-17 remainder. In the step coordinate $t$ the physical price is $r_0+\sigma t$, $\sigma=-1$ for the two backward passes and $+1$ for the forward pass. Thus the reciprocal series for $1/\ell$ is generated by repeated multiplication by $\sigma/(H-r_0)$, and the derivative of each state acquires the factor $\sigma$. All interval operations round outward; positive division and square-root arguments are checked, and a failure to enclose the full tube aborts rather than accepting the step. The final enclosures are tested by integer cross multiplication.
