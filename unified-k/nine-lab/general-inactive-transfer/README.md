# Inactive-prefix transfers and sharper canonical score bounds

**Scope.** A transfer criterion reuses older fixed-degree inactive-prefix certificates, and a separate pointwise inequality strengthens the active-score bound using a shorter-support guarantee. At nine seller costs this transfer rules out four to seven inactive positive ranks at a minimizing seller; eight inactive ranks give zero score. This result does not independently exclude other activity patterns, give the sharp nine-cost value, or run a new full-cube subdivision.

## 1. Model, alignment and actual odds

Work in the adverse-welfare tie model: a seller accepts at price equality, a buyer takes least acceptance among profit maximizers and opts out at zero profit. The independent buyer and seller are nonnegative with finite means and positive first best. Normalize the least seller cost to zero and the tested high value to 1, so $0=c_0<c_1<\cdots<c_{k-1}<1$ with positive masses $f_\ell$. Use $E(v)=\sum_\ell f_\ell(v-c_\ell)_+$ and $M=\mathbb EC$. The actual comparison odds $K>0$ specify the scaled canonical prefix $n_K=N_K/(1/(1+K))$, with $N_K$ from the [finite-support theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md). An analytical upper cap $T\ge K$ may differ from the actual odds.

Missed-cost cutoffs are nested. Suppose exactly the first $j\ge1$ positive ranks are inactive (zero canonical score), leaving $r=k-1-j\ge1$ live ranks. Set $s=\theta_{j+1}(1)$, $q=F(c_j)$ and $w=\mathbb E[C\mid C\le c_j]$. For the block alignment of [six-cost INACTIVE §§1–3](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/six-cost/INACTIVE.md) and [MAP_R5 §11](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/MAP_R5.md), only relabel the live suffix by $i=1,\ldots,r$. The proof uses the same finite blocks and cost steps for arbitrary $j,r$:
- If a block starts at rank $l$, end it at the first maximum of the remaining suffix profits. Within each block all high cutoffs are the same. Consequently inactivity ends at a block boundary and $c_j\le s<c_{j+1}$. We have $0<w<s$. If $E(s)\le M/K$, induction over earlier cost steps gives zero raw positive part and hence $n_K(s)=0$. Thus live activation implies $E(s)=q(s-w)>M/K$.
- The aligned costs are $C_i=1-P_iY_i\le c_{j+i}$, $P_i=\prod_{l\le i}(1-a_l)$, $P_0=1$, where $a_i=f_{j+i}/F(c_{j+i})$, $P_r=q$ and $1>Y_1=1-s\ge\cdots\ge Y_r>0$. Within a block $qY_i$ is the profit at its selected rank. Earlier low prices and all masses are fixed. The aligned mean is $M'\le M$ with $M'\ge qw>0$.
- Write $U_i=1-P_{i-1}Y_i$, $W_i=a_iY_i$, $S_i=\sum_{l<i}W_l$, $D_i=E_{\rm align}(U_i)/q=1-Y_i+S_i-w$, $G_i$ for the aligned live contribution to $D_i$, namely $S_i-Y_i+P_{i-1}Y_i$. The ordering gives $\theta_{j+i}(1)\le U_i<C_i$, and $U_i\ge s$. Each original high weight satisfies $f_{j+i}(1-c_{j+i})\le qW_i$.

Write $m'=M'/q$, $A=1-w/s$, $\eta_j=(j/(j+1))^{j+1}$, and $\ell_i(T,j)=\eta_j T w(T A U_i/m'-1)$. When the conditioned $(k-1)$-cost seller supports a welfare floor $g\ge T/(1+T)$, one may use $n_K\le K+1$ through the original largest cost. The fixed coefficients in the upper envelope are zero at cost zero, the low-cost AM–GM bound (capped at $T+1$) and $T+1$ at every live-index cost. The retained additive term is $K$, not $T$. Their ordering makes the weighted average nondecreasing with buyer value; moving high-index costs down adds weight at the largest coefficient. Evaluating at $U_i$ then inserting $\ell_i$ gives the inherited majorant
$$
 S_{\rm high}(K)+(T-K)q\sum_i W_i \le
 B(T,j)=q\sum_i W_i\left[T+\frac{(T+1)G_i-m'+\ell_i(T,j)}{D_i}\right].
$$
The debit excludes equality when $T>K$ and $B\le1$. This does not require inactivity, stationarity, or monotonicity of the cleared polynomial at a different odds. Conversely, an old certificate at $T$ with no strict cap gap need not exclude equality.

## 2. Reuse of a fixed certificate with more inactive ranks

At the same aligned live coordinates compare $(T_0,j_0)$ to $(T_1,j_1)$, where $0<T_1<T_0$ and $j_1\ge j_0\ge1$. Let
$$
 d=T_0-T_1,\quad e_1=\eta_{j_1}T_1-\eta_{j_0}T_0,\quad
 e_2=\eta_{j_1}T_1^2-\eta_{j_0}T_0^2.
$$
The new-minus-old bracket at rank $i$ is exactly
$$
 -d(1+G_i/D_i)+e_2\,\frac{w A U_i}{m'D_i}-e_1\,\frac{w}{D_i}.
$$
Here $0\le w A U_i/(m'D_i)\le1$ because $M'\ge qw$ and $A U_i\le U_i-w\le D_i$. If $e_1\ge0$ and $e_2\le d$, the bracket is nonpositive (for negative $e_2$ its contribution is nonpositive). If $e_1<0$, then $e_2=e_1T_1-\eta_{j_0}T_0d<0$. Physical activation at $K\le T_1$ gives $A U_i/m'\ge E(s)/M'>1/K\ge1/T_1$. Thus
$$
 e_2 A U_i/m'-e_1< e_2/T_1-e_1=-\eta_{j_0}T_0d/T_1<0.
$$
This second comparison requires a physical active seller. It is not nonnegativity of the new polynomial at every point of the old closed cube.

If either sign criterion holds, then a certificate $B(T_0,j_0)\le1$ on the corresponding old shape/ratio domain also gives $B(T_1,j_1)\le1$ on its physical active domain. The proof does not identify a physical old seller sharing those coordinates: the algebraic polynomial certificate already covers them. Its denominator clearing factors must be positive at the point being used.

### Nine seller costs with four or fewer live ranks

Use the [certified eight-cost $r\le4$ cubes](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md) at $T_0=454362/100000$, $j_0=7-r$. At $T_1=448146/100000$ and $j_1=8-r$, the conditions hold exactly:

| Live ranks $r$ | Inactive ranks at nine costs $j_1$ | Sign of $e_1$ | Sign of $d-e_2$ |
| ---: | ---: | ---: | ---: |
| 1 | 7 | − | + |
| 2 | 6 | + | + |
| 3 | 5 | + | + |
| 4 | 4 | + | + |

The [unrestricted eight-cost proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/07dfff33cedae2c7893bcd7bcdc71130f3a2665b/unified-k/eight-lab/order-split-witness-cap/README.md) gives a valid conditioned floor $g=204903/250000$. The [exact nine-cost witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) has ratio $<U_9=817566823906909671/10^{18}<T_1/(1+T_1)<g$. The strict gap gives a normalized nine-cost attaining adverse pair with actual odds $K<T_1$ and canonical high equality by the [attainment and high-witness construction](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/ADJACENT.md). Thus a positive $T_1-K$ debit excludes $j_1=4,5,6,7$ at any candidate to which this normalization applies. For $j_1=8$ the score is zero. Neither $r=5$ nor $r=6$ passes this sufficient scalar test; that is not a counterexample to a different transfer, a limit on a new certificate, or an exclusion of those branches.

## 3. Stronger cap by conditioning below the top

Let $g\le\gamma_{k-1}$ and $g>T/(1+T)$. Let $f=f_{k-1}=a_r$, $M_{\rm low}=M-fc_{k-1}$, $\rho=(1-g)(K+1)$ and $\zeta=(1-g)(T+1)<1$. The general [prefix-conditioning proof (3)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/PREFIX_REDUCTION.md) applies pointwise through $c_{k-1}$:
$$
 n_K(u)\le\left[K+\rho-\frac{M-\rho M_{\rm low}}{E(u)}\right]_+,\qquad
 0<u\le c_{k-1};\qquad n_K(0)=0 .
$$
It follows by comparing the unscaled canonical recursion with that of the conditional shorter seller at loss target $1-g$. Positive bids and adverse ties agree below the removed cost, with acceptance scaled uniformly. Shorter-support low and high feasibility bound the child numerator in original mass units by $(1-g)[E(u)+M_{\rm low}]$. The larger benchmark and smaller target for the shortened seller are used in the recursive comparison, not just in a final scalar inequality. The right-hand raw upper expression is increasing in $u$ because $M-\rho M_{\rm low}>0$. Taking the nonnegative running maximum preserves it. This proof uses neither a failing original high test nor first-cost activation.

Set $\delta=(1-\zeta)M'+\zeta fC_r$; thus $0<\delta\le M-\rho M_{\rm low}$ because $\rho\le\zeta$ and alignment only lowers prices. At a fixed live target $i$, for every original $u\le\theta_{j+i}(1)$ the actual bound is at most $[B_i]_+$ where
$$
 B_i=T+\zeta-\frac{\delta}{qD_i}.
$$
This uses $E(u)\le E_{\rm align}(U_i)=qD_i$ and only original $u\le c_{k-1}$. Since the target itself is live, its positive score forces $B_i>0$. In proving its running-maximum estimate, fix this one positive cap for all parent and child arguments of the original recursion through that target.

Clip each low AM–GM coefficient at $B_i$, use $B_i$ at all live ranks, and keep the zero coefficient zero. These coefficients are ordered for this target, so the monotone-upper-envelope and downward-alignment arguments still work. At $U_i$ the low contribution is at most the old $\ell_i$ and the live contribution becomes $B_iG_i$. Hence
$$
 S_{\rm high}(K)+(T-K)q\sum_i W_i
 \le B(T,j)-q\sum_i \frac{W_iG_i}{D_i}
                       \left(1-\zeta+\frac{\delta}{q D_i}\right).
$$
The debit is nonnegative. Since $qD_i=E_{\rm align}(U_i)\le1$, replacing its parenthesis by $1-\zeta+\delta$ is a weaker valid bound. It avoids increasing each $D_i$ denominator power. The underlying comparison is analytic; a candidate new closed-cube cover with this bound must still be verified separately.

## 4. Optional refinements; not used in the nine-cost transfer

**Deeper conditioning.** For target $i$, use only original costs strictly below rank $j+i$ (exactly $j+i$ costs). Original argument values satisfy $u\le\theta_{j+i}(1)\le U_i<C_i\le c_{j+i}$, so [the same conditioning proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/PREFIX_REDUCTION.md) applies all the way to the original target. For a floor $g_i\le\gamma_{j+i}$ with $g_i>T/(1+T)$ set $\zeta_i=(1-g_i)(T+1)$ and $\delta_i=M'-\zeta_i\sum_{\ell<j+i}f_\ell C'_\ell$, where $C'_\ell$ denotes the aligned full cost list. Written as $(1-\zeta_i)$ times retained mean plus removed mean, all coefficients are nonnegative. Thus $0<\delta_i\le$ the corresponding original debit, and $T+\zeta_i-\delta_i/(qD_i)>0$ by that target's original positivity. The same proof gives the branch bound and debit with this per-target cap. Taking the minimum of several valid positive caps preserves the bound. At the same $g<1$ the smaller retained mean strictly tightens the cap if another positive-cost atom is removed; if two different floors are used, compare the actual caps or require the deeper floor to be no smaller.

**Clipped low AM–GM bound.** Write $b=m'/T$, $z=A U_i/b>1$, and, for a positive low-cost atom with price $c_\ell$, $t=A c_\ell/b$. For $t\le1$ its coefficient is zero. Otherwise put $y=t^{-1/j}$ and $\beta=B_i/T>0$. Replacing the coefficient with $\min\{Tj(1-y),B_i\}$ in the step giving $\ell_i$, use $(z-t)/(z-1)\le1$. This replaces $\eta_j$ by the maximum of $y^j\min\{j(1-y),\beta\}$ over $0\le y\le1$. That maximum is $\eta_j$ for $\beta\ge j/(j+1)$; otherwise it is $\beta(1-\beta/j)^j$, attained at the crossover of the two branches. This is an upper bound even if the actual $t$ range omits the crossover. It is not an arithmetic certificate for any new interval box.

## 5. Reproduction

~~~sh
python3 -B verify_general_inactive_transfer.py
python3 -B verify_general_inactive_prefix_extra.py
python3 -B audit_general_inactive_transfer.py
~~~

See [AUDIT.md](AUDIT.md) for the pinned premises, the exact $r\le4$ transfer checks, and the independent money-coordinate scope. No repository or system dependency is needed for those three light regressions. They are not full replays of the earlier eight-cost cubes or proof of the remaining nine-cost branches.
