# Count-uniform collapse-leakage sandwich for inactive attaining sellers

**Scope.** A new count-uniform necessary inequality combining the fixed-live
collapse lower bound on the first-transition score with the score-aware prefix
leakage upper bound. All coefficients are independent of the inactive rank
count $\ell$. The inequality is proved exactly and verified on synthetic trees.
It strengthens the existing inactive-mass floor whenever the Jensen debit
$\delta(Z)>0$, but **does not by itself exclude** the remaining one- and
two-inactive-rank cases at nine costs; the explicit barrier is documented in
[BARRIER.md](BARRIER.md). No git operations, no delegation, single core.

## Setting and notation

Use the frozen finite canonical high-tree model of LIVE_BLOCK and
PREFIX_LEAKAGE at an adverse attaining seller with high value $1$, minimum
seller cost $0$, and last inactive positive rank $\ell\ge1$. Write
$F=F_\ell$, $Q=f_0/F$, $\eta=1-Q$, $C=1/F$, $b=c_\ell$, $c=c_1$,
$\mu=\sum_{i\le\ell}f_ic_i/F$, $d=M/F=C-1-z+\mu$,
$z=\sum_{i>\ell}f_i(1-c_i)/F$, actual odds $K$, $h=d/(KQ)<c$,
$B=L(b)=b-\mu$, $A=KB-d=K(B-Qh)$, $\kappa_0=Qb/B$.
The live-only tree has nonroot weight $W$ and weighted level $G$; total
nonroot weight is $H$. The first-transition score and gain are
$J_0=C+dW-KG=\sum_e w_eg_en(u_e)$ and $Z=\sum_e w_eg_e$.
The collapsed-support comparison odds are $\bar K>K$ with strict gap
$g=\bar K-K>0$ (certified by the shorter-support unrestricted guarantee).
The count-independent Jensen debit is
$\delta(Z)=\beta(Z/W)(Z/W-L_0)_+$ with
$L_0=\eta b-\mu$, $t=(B-Qh)/(b-h)$,
$\beta=t/(2(V_{\max}-c)\eta)$, and $V_{\max}$ any upper bound on live
parent values.

## Early lemma: the count-uniform sandwich

**Lemma 1 (collapse-leakage sandwich).** At any inactive attaining profile,

$$
\frac{g\,(C+dW)}{\bar K}
\;\le\; J_0
\;\le\; \frac{Z}{\kappa_0}\left(K-\frac{d}{B-\delta(Z)}\right)
\;\le\; \eta\,(z-QcW)\,\frac{B}{Qb}\left(K-\frac{d}{B-\delta(Z)}\right).
\tag{$\star$}
$$

Every coefficient on the right-hand side ($Q,b,B,h,c,\eta,\beta,L_0,V_{\max}$)
is independent of $\ell$ and of the number of live ranks.

**Proof.** The left inequality is the fixed-live collapse bound
(FIXED_LIVE_COLLAPSE.md §3, equation (3) with the §5 uniform credit
dropped): $J_0\ge(\bar K-K)G+\sum_{\rm live}w_v[\mu+(\bar K-n_v^c)\Delta(v)]
\ge g(C+dW)/\bar K$, where the last step uses equation (1)
$C+dW=KG+J_0$ and $J_0\ge g(C+dW)/\bar K$ rearranged.

The middle inequality is the score-aware inverse-moment upper
(PREFIX_SCORE_LEAKAGE.md §4): the concave envelope
$\Phi(x)=\min(n(b),(K-d/x)/\kappa_0)$ gives
$\kappa_0 J_0\le KZ-dR_p$ with $R_p=\sum_e w_eg_e/x_e$, and Cauchy with the
cutoff mean $x_e\le B-\delta(Z)$ gives $R_p\ge Z/(B-\delta(Z))$. Hence
$\kappa_0 J_0\le KZ-dZ/(B-\delta(Z))$, which rearranges to the displayed
bound. The function $\delta\mapsto(K-d/(B-\delta))/\kappa_0$ is strictly
decreasing on $[0,B-d/K)$ (derivative $-d/(B-\delta)^2/\kappa_0<0$), so the
bound is strictly stronger than the $\delta=0$ value $ZA/(Qb)$ whenever
$\delta(Z)>0$.

The right inequality is the gain bound
(PREFIX_SCORE_LEAKAGE.md §2): $Z\le\eta(z-QcW)$, combined with
$1/\kappa_0=B/(Qb)$. $\square$

**Corollary 1 (count-uniform mass floor).** Dropping the nonnegative debit
$\delta(Z)$ and using $z\le(1-b)\log C$ (LIVE_BLOCK), $C/\log C\ge e>19/7$,
$B-Qh\le b-h$, and $C\le(K+1)z$:

$$
\eta\;\ge\;\frac{g\,C\,Qb}{\bar K\,z\,K\,(B-Qh)}
\;\ge\;\frac{g\,Q\,b}{\bar K\,K\,(1-b)\log C\,(b-h)/C}.
$$

At $\delta(Z)=0$ this recovers the THREE_LIVE (1) bound
$C+dW\le KG+N_0\eta(z-QcW)$ with $QN_0\le K(B-Qh)/b$, so the sandwich is a
strict strengthening exactly when the Jensen debit is positive.

## Improvement over the existing floor

The existing floor (FIXED_LIVE_COLLAPSE.md §6) uses the broad score cap
$n(b)\le K+1$:
$J_0\le Z(K+1)\le\eta z(K+1)$, giving
$\eta>(19/7)\,g/(\bar K(K_++1))$.
The sandwich replaces $K+1$ by $(K-d/(B-\delta(Z)))/\kappa_0$.
At $\delta=0$ the replacement factor is

$$
\frac{A/(Qb)}{K+1}=\frac{K(B-Qh)}{Qb(K+1)}.
$$

Since $B-Qh\le b-h<b$ and $Q>69/200$ (BLOCK_TRANSFER), this factor can be
substantially below $1$ when $b$ is small or $Q$ is large, strengthening the
mass floor proportionally. When $\delta(Z)>0$ the strengthening is strict and
increases with $\delta(Z)$.

## Test at $k=9$, $\ell=1,2$

The exact rational constants are:

| $\ell$ | collapsed support | $\bar K$ | $g=\bar K-K_+$ | existing floor |
|---|---|---|---|---|
| 1 | 8 | $81961228086382037/18038771913617963$ | $\approx0.0621546$ | $\eta>1/148$ |
| 2 | 7 | $82224527686805553/17775472313194447$ | $\approx0.1442696$ | $\eta>1/65$ |

where $K_+=4481460/10^6$ is the exact nine-cost witness odds cap.

Running `python3 -B verify_collapse_leakage_sandwich.py` verifies:

1. **357 synthetic transitions**: the inverse-moment upper
   $\kappa_0J_0\le KZ-dR_p$ and $R_p\ge Z/B$ hold exactly.
2. **63 debit checks**: the curved branch $(K-d/(B-\delta))/\kappa_0$ is
   monotone decreasing in $\delta$, confirming the strict strengthening.
3. **31 sandwich-consistent configurations**: the full chain ($\star$) holds
   on synthetic trees satisfying the gain bound.
4. **Exact constants**: $g_8,g_7>0$, $g_7>g_8$, and the existing floors
   $\eta>1/148$, $\eta>1/65$ reproduce exactly.

These are finite regression checks of the analytical derivation, not a
claimed domain coverage proof.

## Result at $k=9$, $\ell=1,2$: explicit barrier

The sandwich ($\star$) does **not** exclude the remaining one- and
two-inactive-rank cases at nine costs. The barrier is precise:

- The collapse lower bound $g(C+dW)/\bar K$ scales with $C+dW$, which is
  bounded below by $C$ but can be close to $C$ when $W$ is small.
- The score-aware upper bound scales with $\eta(z-QcW)$, which can be large
  when $\eta$ is large (the regime not covered by the existing small-$\eta$
  floors).
- The Jensen debit $\delta(Z)$ is positive only when $Z/W>L_0=\eta b-\mu$.
  Since $Z/W\le\eta(z/W-Qc)$, a positive debit requires $z/W$ large, which
  forces $W$ small. But small $W$ also shrinks the collapse credit
  $(1-z/C)\mu W$ in the §5 bound, partially offsetting the gain.
- No certified lower bound on $\delta(Z)$ is currently available that is
  uniform in the tree structure. Without it, the curved branch cannot be
  guaranteed to bite.

See [BARRIER.md](BARRIER.md) for the full analysis, including the exact
parameter regimes where the sandwich margin is positive and what additional
ingredient would close the case.

## Critique of sibling transfer approaches

The sibling transfer methods (unified-k/nine-lab/general-inactive-transfer/
and five-live-transfer/) exclude $\ell\ge3$ at nine costs via polynomial
certificates on block-aligned coordinates. Two structural limitations
prevent their direct extension to $\ell=1,2$:

1. **Finite coefficients.** The two cases use coefficients 1/4 and
   8/27, respectively. The limit 1/e concerns large inactive counts.
   See [transfer](../transfer/README.md) for the failed sign tests.
2. **Certificate reuse direction.** The existing certificates are proved at
   $T_0=454362/100000$ for eight-cost cubes with $j_0=7-r$ inactive ranks.
   Transferring to $T_1=448146/100000$ at nine costs requires $j_1=8-r$.
   For $r=7,6$ (i.e. $\ell=1,2$) the old cube has $j_0=0,1$, where the
   eight-cost certificate structure (which assumes $j_0\ge2$ for the AM-GM
   low-cost bound) does not directly apply. A new closed-cube cover would
   need to be built and verified from scratch.

The collapse-leakage sandwich ($\star$) is orthogonal to the transfer
approach: it uses the score-aware tree inequalities rather than aligned
polynomial certificates, and its coefficients are count-uniform by
construction. Combining both — transfer for the aligned coordinate bounds
and the sandwich for the score-side constraints — is a plausible direction
for closing $\ell=1,2$, but requires a certified lower bound on $\delta(Z)$
that neither approach currently provides.

## Reproduction

```sh
python3 -B verify_collapse_leakage_sandwich.py
```

Uses only Python 3.10+ standard library (fractions, random). Must not be run
with `-O`. No repository or system dependencies beyond the pinned constants
documented above.
