# One switch for any globally minimizing seller whose high buyer always posts

**Claim (conditional rigidity, true welfare).** Consider a globally minimizing one-high pair as in [SUPPORT.md](SUPPORT.md), under independent nonnegative finite-mean values and costs, acceptance at equality and adverse buyer ties (opt out at zero profit). Write $T>0$ for the essential maximum seller cost, $H>T$ for the single buyer value above $T$, and $F$ for the seller CDF. Assume, in addition, that

$$
 P(s)=(H-s)F(s)\quad\text{is nonincreasing on }[0,T].
 \tag{P}
$$

Then for some $\ell<a<T$,
$$
 F(s)=\frac{H-T}{H-\max\{a,s\}}\qquad(0\le s\le T),
 \qquad E(\ell)=\lambda m/\gamma,\quad E(s)=\int_0^sF,\quad m=\mathbf E C,
 \tag{1}
$$
where $\gamma=\Gamma$ is the global welfare ratio and $\lambda=1-\gamma$. Moreover, a minimizing buyer for this seller is precisely the flat-loss buyer of Bellam v2, [§5, Theorem 5](https://arxiv.org/html/2612.03036v2#S5), after rescaling the parameters to $H/T,a/T$. This is an exact reduction to that family, **not** a proof that every global minimizer satisfies (P), nor an optimization of its two numerical parameters. No numerical interval for $\Gamma$ is needed.

The proof uses the [canonical feasibility theorem](CANONICAL.md) at the attained global target, and the compact one-high setting. It does not assume that a smooth optimizer exists, or that an endpoint of the terminal equal-revenue interval is a two-sided contact.

## 1. Posting and the strict canonical prefix

(P) gives $F(0)\ge(H-T)/H>0$ and, for $0\le s<t\le T$,
$$
 0\le F(t)-F(s)\le (t-s)F(s)/(H-t).
$$
Thus $F$ is Lipschitz on $[0,T]$, with an atom at zero and no other atoms (in particular none at $T$). Almost everywhere write $f=F'$ and $0\le f\le F/(H-s)$. For any $v\le H$ the least optimal bid is exactly $R$ when $R<v$: on the positive-profit range the buyer objective is $P(s)(v-s)/(H-s)$, with the second factor nonincreasing, and above $T$ the acceptance probability is one. At $R\ge v$ adverse opt-out applies. The exact missed-cost threshold is therefore $c$ for every $c<v$.

Write $N$ for the continuous canonical reserve prefix, zero on $[0,\ell]$. It satisfies $n=N(T)\le1$. The law $dN$ below $T$, padded at $T$ to mass one, is pointwise feasible for every low $v\le T$ and the selected $H$: truncating reserves at $T$ does not help the adversary against these values. Against a minimizing pair every reserve has aggregate loss at least $\lambda$ times first best, hence every positive buyer atom is tight for this padded law. In particular
$$
 S_N(H)=\int_{(0,T]}(H-c)N(c)\,dF(c)=\lambda H>0 .
 \tag{2}
$$
This implies $\ell<T$. In fact $n<1$ follows here directly from the general strict-prefix property for globally minimizing sellers, but the proof below needs only $n\le1$.

For completeness on $[\ell,T]$ the raw equation
$$
 E(s)N(s)=\gamma E(s)-\lambda m+\int_\ell^s(s-c)N(c) f(c)\,dc
 \tag{3}
$$
is indeed active. Solve the linear system
$$
 E N'=(\gamma-N)F+A,\qquad A'=N f,\qquad N(\ell)=A(\ell)=0 .
 \tag{4}
$$
It has a unique absolutely continuous solution since $E\ge E(\ell)>0$ there and all coefficients are bounded measurable; $N'$ has a continuous absolutely continuous representative by (4), interpreted from the right at $\ell$. Differentiation gives $(E^2N')'=\gamma E f\ge0$ and $N'(\ell+)=\gamma F(\ell)/E(\ell)>0$. Hence the solution increases strictly, and integrating (4) gives (3). The running maximum thus agrees with the raw equation and uniqueness in the canonical theorem identifies this solution with the prefix. In particular $A=\int_\ell^s N f\ge0$. We never differentiate $N'$ across the activation point.

## 2. An atomless exact low buyer

Use one high buyer unit and construct a finite low measure $Q$ with density $q$ on $(\ell,T)$ and no atoms whatsoever. Define $w$ by
$$
 w''=wf/E,\qquad w(T)=H-T,\qquad w'(T)=-1,\qquad q=wf/E .
 \tag{5}
$$
The bounded-coefficient terminal system has a unique solution with absolutely continuous first derivative. Its integral representation
$$
 w(s)=H-s+\int_s^T(v-s)w(v)f(v)/E(v)\,dv
$$
gives $w\ge H-s$ by positive Volterra iteration (iterated bounded kernels have factorially decreasing norm bounds). Thus $q\ge0$ is bounded. Its mass $b=\int_\ell^T q>0$ since (2) requires positive seller mass above $\ell$. Set $Y(s)=Q((s,T])$, extending $w$ to $[0,\ell]$ by $H-s+\int(v-s)^+dQ(v)$. Then $w'=-(1+Y)$ and $w(s)\le(1+Y(s))(H-s)$ everywhere.

In true welfare the aggregate loss of this unnormalized buyer at any $0\le R\le T$ is
$$
 \int_{(\ell,R]} E(v)\,dQ(v)+\int_{(R,T]} w(c)\,dF(c)
$$
(where the first term is zero for $R\le\ell$). Its derivative is zero a.e. on $(\ell,T)$ by (5), and at most zero below $\ell$. It is continuous on $[0,T]$, since $Q$ has no atoms and the atom of $F$ at zero is always excluded. Above $T$ the low buyers remain shut down, while the high trades efficiently until it too shuts down. The loss is therefore minimized on $[\ell,T]$. On that interval the padded law from §1 is supported and is tight for every value in this new buyer by (2)–(3), since the expected low loss equals $(1-N(v))E(v)+S_N(v)$. Thus the constructed buyer really minimizes globally, with minimum loss exactly $\lambda$ times first best, at **every** reserve in $[\ell,T]$. No regularity of the original low buyer is required.

## 3. Arbitrary one-sided controls

Set $\theta(s)=(H-s)f(s)/F(s)\in[0,1]$ a.e.; then
$$
 F(s)=\exp\!\left(-\int_s^T\frac{\theta(t)}{H-t}\,dt\right) .
$$
For any measurable $0\le\eta\le1$, use $\theta_\varepsilon=(1-\varepsilon)\theta+\varepsilon\eta$ with $0<\varepsilon<1$, keeping $H,T$ fixed, to define $F_\varepsilon$ by the same formula, setting the CDF to zero below zero and one above $T$. This is a probability seller with positive atom at zero and the same upper endpoint: every terminal interval still has positive integral of $\theta_\varepsilon$ because $\theta_\varepsilon\ge(1-\varepsilon)\theta$. (P) holds, so all bids of the constructed buyer are preserved, including shutdown at equality. No lower support gap need be preserved: global feasibility applies to every seller. Put $\phi_\varepsilon=F_\varepsilon-F$. On $[0,T]$
$$
 \phi_\varepsilon/\varepsilon\longrightarrow h(s)
   =-F(s)\int_s^T\frac{\eta(t)-\theta(t)}{H-t}\,dt
$$
uniformly, and the total variation of $d\phi_\varepsilon$, including the changing zero atom, is $O(\varepsilon)$ by the explicit density formula.

At the fixed target $\lambda$, let $N_\varepsilon$ be the perturbed canonical prefix. It converges uniformly on $[0,T]$ to $N$: $m_\varepsilon\to m$, $E_\varepsilon\to E$ uniformly and $\ell_\varepsilon\to\ell$ by the positive CDF lower bound. On a common strip starting at any fixed $0<\ell_0<\ell$ the coefficients of the system (4) converge uniformly in essential norm, with nonvanishing $E_\varepsilon$. Solutions initialized at the moving $\ell_\varepsilon$ differ by $o(1)$ at the later initial point (uniformly bounded coefficients), then uniformly by Gronwall's inequality; both prefixes vanish before the earlier activation. Formula (4) applies equally to each perturbed seller by (P).

Use $dN_\varepsilon$ below $T$ with padding at $T$ as the comparing probability law. It is feasible for the constructed buyer against $F_\varepsilon$ at the global target, whereas every reserve against $F$ incurs at least the target loss. To expand this comparison put $B_\varepsilon(v)=\int_0^v\phi_\varepsilon(s)\,ds$. At a low value $v$ the averaged loss change is exactly
$$
 (1-N_\varepsilon(v))B_\varepsilon(v)
 +\int_{0<c<v}(v-c)N_\varepsilon(c)\,d\phi_\varepsilon(c);
$$
the first-best change is $B_\varepsilon(v)-B_\varepsilon(T)$. The high loss change is $\int_{0<c\le T}(H-c)N_\varepsilon(c)\,d\phi_\varepsilon(c)$ and its first-best is unchanged. There is no zero-atom shading term because $N_\varepsilon(0)=0$. Subtract $\lambda$ times the first-best changes and sum. Replacing the perturbed prefixes by $N$ costs $o(\varepsilon)$ by the total-variation estimate. Integrate the resulting $\int wN\,d\phi_\varepsilon$ by parts ($N(0)=0,\phi_\varepsilon(T)=0$), apply Fubini and divide by $\varepsilon$; the comparison reads
$$
 0\ge\int_0^T h(s)J(s)\,ds,\quad
 J=(1+Y)N+D-wN',\quad
 D(s)=\lambda(b-Y(s))+\int_{(s,T]}(1-N(v))\,dQ(v).
 \tag{6}
$$
Here $D>0$ everywhere: $N(v)<1$ for all $v<T$ by strict increase above $\ell$ and $N(T)\le1$, $Q$ has no endpoint atom, $\lambda>0$ and $b>0$. With $K(t)=\int_0^t F(s)J(s)\,ds$, this is
$$
 \int_0^T\frac{K(t)}{H-t}(\eta(t)-\theta(t))\,dt\ge0 .
$$
Varying on arbitrary measurable subsets yields $\theta=0$ almost everywhere on $\{K>0\}$, and $\theta=1$ almost everywhere on $\{K<0\}$. This does not require any open interval of slack in the control.

## 4. The strict sign identity

Below $\ell$ one has $J=D>0$, so $K(\ell)>0$. On $[\ell,T]$ use the right-hand representative of $N'$ at $\ell$. All factors of $J$ are absolutely continuous there by (4)–(5). In particular $Y'=-q$, $D'=(N-\gamma)q$ a.e.; no singular measure or atom is omitted. Differentiating (4) gives $EN''=\gamma f-2FN'$. Hence
$$
 J'=2(1+Y)N'-\gamma q-wN''
    =2(1+Y+wF/E)N'-2\gamma wf/E .
$$
Substituting (4) again gives the decisive identity
$$
 \boxed{\ (E^2J)'=2E\left\{\gamma[(1+Y)F-w f]+(1+Y)A+F D\right\}>0\quad\text{a.e. on }(\ell,T).\ }
 \tag{7}
$$
The bracketed difference is nonnegative by $w\le(1+Y)(H-s)$ and $f\le F/(H-s)$; the last term is strictly positive. Thus $E^2J$ is strictly increasing on this interval, *even though $J$ can jump at activation*. As $E,F>0$ there, $K'=FJ$ can change sign at most once there, from negative to positive, with no interval of zero derivative.

If $K(T)>0$, by continuity $\theta=0$ almost everywhere on some terminal interval, contradicting that $T$ is the essential upper cost. Likewise $K$ cannot remain nonnegative throughout $(\ell,T)$: the preceding strict shape would force $K>0$ except at finitely many points, hence $\theta=0$ a.e. on all of $[0,T]$, again impossible. Consequently $K$ crosses zero downwards at a unique $a\in(\ell,T)$ and remains negative on $(a,T)$ (possibly returning to zero at $T$). Thus $\theta=0$ a.e. before $a$ and $\theta=1$ a.e. after $a$, giving (1).

Finally $f=0$ before $a$, so (5) places no low buyers there. In coordinates with $T=1$, write $\varphi=w-(H-s)$; then $\varphi(1)=\varphi'(1)=0$, $\varphi''=q$, and $E\varphi''=(H-1)(1+\varphi/(H-s))/(H-s)$. This is exactly Bellam's equation (5) with buyer masses measured in units of the high atom. Uniqueness of the terminal system and normalization identify the claimed buyer. Since all such Bellam instances are feasible globally, if any global minimizing one-high pair satisfies (P), the global value is exactly the minimum of Bellam's two-parameter objective over $H/T>1$, $0<a/T<1$. This last implication asserts neither (P) nor a numerical minimizer. ∎
