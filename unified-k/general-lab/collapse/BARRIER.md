# Explicit barrier: why the sandwich does not close k=9, l=1,2

## The sandwich restated

$$\frac{g(C+dW)}{\bar K}\;\le\;\eta(z-QcW)\frac{B}{Qb}\left(K-\frac{d}{B-\delta(Z)}\right).\tag{$\star$}$$

Define the **margin** $M = \text{RHS} - \text{LHS}$. The discussion below concerns relaxed parameters only. It establishes
no physical counterexample. See [the one-rank correction](ONE_DEBIT.md)
for a strictly positive uniform debit, and [MASS](../MASS.md) for
the updated conditional floors.

**Regime A.** Increasing η alone need not decrease the margin.
The other parameters also depend on the seller.

**Regime B: small $b-h$.** The factor $(K-d/(B-\delta))/\kappa_0$ at
$\delta=0$ equals $A/(Qb)=K(B-Qh)/(Qb)$. When $b-h$ is small (last inactive
cost close to the activation threshold), $B-Qh=b-\mu-Qh$ is small, making
the upper bound *stronger* (smaller RHS). However, $b-h$ small also means
$\mu$ is close to $\eta b$ (since $\mu\ge\eta h$ and $\mu\le\eta b$), which
shrinks $B=b-\mu$ and hence shrinks $\kappa_0=Qb/B$... the net effect on
$A/(Qb)=K(B-Qh)/(Qb)$ is:
- Numerator $B-Qh$ decreases with $b-h$
- Denominator $Qb$ is independent of $h$
So small $b-h$ strengthens the upper bound. But $b-h$ cannot be arbitrarily
small: $h=d/(KQ)$ and $d=C-1-z+\mu$, coupling $h$ to $C,z,\mu$.

**Regime C: $\delta(Z)=0$.** When $Z/W\le L_0=\eta b-\mu$, the Jensen debit
vanishes and the sandwich reduces to the THREE_LIVE bound. This occurs when
the first-transition gain per live weight is below the threshold $L_0$.
Since $Z/W\le\eta(z/W-Qc)$, a sufficient condition is
$z/W\le Qc+L_0/\eta=Qc+b-\mu/\eta$. For large $W$ (dense live tree) this
holds easily, and the sandwich provides no strengthening over THREE_LIVE.

## What would close the case

Three independent ingredients could each potentially close $\ell=1,2$:

### 1. Certified lower bound on $\delta(Z)$

If one can prove $\delta(Z)\ge\delta_0>0$ at any inactive attaining
candidate, the curved branch strengthens the upper bound by the factor

$$\frac{K-d/(B-\delta_0)}{K-d/B}=\frac{(K(B-\delta_0)-d)B}{(KB-d)(B-\delta_0)}.$$

For this to exclude, one needs
$\delta_0$ large enough that the strengthened RHS drops below the LHS.
The required $\delta_0$ solves

$$\eta(z-QcW)\frac{B}{Qb}\left(K-\frac{d}{B-\delta_0}\right)=\frac{g(C+dW)}{\bar K}.$$

A lower bound on $\delta(Z)$ requires a lower bound on $Z/W$ above $L_0$.
From §6 of PREFIX_SCORE_LEAKAGE, $Z\ge U_{\rm tr}/N$ with
$U_{\rm tr}=(bC(1+H)/B)[\eta h+(\mu-\eta h)/L_+]$. So
$Z/W\ge U_{\rm tr}/(NW)$. The obstacle: $W$ appears in the denominator and
no uniform upper bound on $W$ is known that is tight enough.

### 2. Tighter coupling of $C$, $z$, and the live hazard sum $a$

LIVE_BLOCK gives $C\ge\exp(a)$, $z\le(1-b)a$, $C\le(K+1)z$ with
$a=\sum_{i>\ell}f_i/F_i$. The ratio $z/C$ satisfies
$z/C\le(1-b)a/\exp(a)\le(1-b)/e$ (maximized at $a=1$). Substituting into
the sandwich LHS $g(C+dW)/\bar K\ge gC/\bar K$ and RHS
$\le\eta z\cdot K(B-Qh)/(Qb)$:

$$\frac{gC}{\bar K}\le\eta z\frac{K(B-Qh)}{Qb}
\implies \eta\ge\frac{g}{\bar K}\frac{C}{z}\frac{Qb}{K(B-Qh)}
\ge\frac{g}{\bar K}\frac{e}{1-b}\frac{Qb}{K(B-Qh)}.$$

With $B-Qh\le b-h$ and $1-b\ge e/(K+1)$:

$$\eta\ge\frac{g\,e\,Q\,b\,(K+1)}{\bar K\,e\,K\,(b-h)}
=\frac{g\,Q\,b\,(K+1)}{\bar K\,K\,(b-h)}.$$

For $\ell=1$ at $k=9$: $g\approx0.0622$, $\bar K\approx4.544$,
$K\approx4.481$, $K+1\approx5.481$. With $Q>69/200$:

$$\eta>\frac{0.0622\times0.345\times b\times5.481}{4.544\times4.481\times(b-h)}
\approx\frac{0.00577\,b}{b-h}.$$

If $b/(b-h)\ge26$ (i.e. $h\ge25b/26$), this gives $\eta>0.15$, exceeding
the existing floor $1/148\approx0.0068$ by a factor of $22$. The barrier is
that $h/b$ can be small: $h=d/(KQ)$ with $d=C-1-z+\mu$, and no lower bound
on $d$ relative to $b$ is currently certified.

### 3. Additional tree-structure constraints on $W$, $G$, $H$

The sandwich treats $W$, $G$, $H$, $Z$ as free within their known bounds.
The actual canonical tree imposes additional coupling (e.g. the radial
identity $(K+1-C/Q)H\ge C/Q+C/D$, the moment bounds (1)-(2) of LIVE_BLOCK,
and the prefix flow identities of PREFIX_SCORE_LEAKAGE §8). A certified
interval subdivision over the joint $(Q,C,b,c,h,\mu,W,G,H,Z)$ space —
similar in spirit to the C++ interval programs used for the five-live
transfer — could potentially close the case. This requires:
- Consistent parameterization respecting $C=\prod_{i>\ell}1/(1-a_i)$ and
  $z=\sum_{i>\ell}f_i(1-c_i)/F_\ell$
- Outward-rounded interval arithmetic for all constraints
- A complete box cover with certified exclusion on every cell

This is a substantial computational undertaking beyond the scope of the
present analytical derivation.

## Summary

| Ingredient | Status | Effect if obtained |
|---|---|---|
| Certified $\delta(Z)\ge\delta_0>0$ | Open | Strictly strengthens RHS; exclusion if $\delta_0$ large enough |
| Lower bound on $d/b$ (hence $h/b$) | Open | Improves mass floor by factor $b/(b-h)$ |
| Full interval subdivision over joint parameters | Not attempted | Potential complete exclusion |
| Larger certified gap $g$ | Blocked | $g$ is pinned by exact shorter-support results |

The count-uniform sandwich ($\star$) is the correct analytical framework for
combining collapse with leakage. The barrier is quantitative, not
structural: the inequality is valid and strictly stronger than existing
bounds when $\delta(Z)>0$, but no certified lower bound on $\delta(Z)$ is
currently available to activate the strengthening.
