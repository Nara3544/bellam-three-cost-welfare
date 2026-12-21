# Independent audit of inactive transfer and conditioning debits

## Result and bounds

The general analytic majorant, transfer, and separate pointwise top/deeper conditioning inequalities pass. At nine costs the scope is the higher inactive counts, not the unresolved diagonal or fewer-inactive branches. The proof uses actual activity computed at $K$, with $T_1$ entering only as coefficient cap; no activity count or stationary condition is transported to the cap. This audit depends on the earlier canonical theorem, the exact eight-cost full-cube certificates and [sharp unrestricted eight-cost result](https://github.com/Nara3544/bellam-three-cost-welfare/blob/07dfff33cedae2c7893bcd7bcdc71130f3a2665b/unified-k/eight-lab/order-split-witness-cap/README.md), not a diagonal-only lower claim.

Exact rational computations give
$$
 \frac{T_1}{1+T_1}-U_9=\frac{7871361545740017}{274073000000000000000000}>0,\qquad
 \frac{204903}{250000}-\frac{T_1}{1+T_1}=\frac{140129919}{68518250000}>0.
$$
With $d=T_0-T_1$, the independently computed $d-e_2$ are:

| $r$ | $d-e_2$ |
| ---: | ---: |
| 1 | $6172633209368392849689/34541896990720000000000$ |
| 2 | $1592903335707417679/10673117280000000000$ |
| 3 | $50513013085771/500000000000000$ |
| 4 | $26494813036749/2000000000000000$ |
| 5 | $-67390467911/384000000000$ |
| 6 | $-7273811703/10000000000$ |

Here $e_1<0$ for $r=1$ and $e_1>0$ for $2\le r\le6$, so the tests genuinely fail in the last two rows. No conclusion on exclusion is drawn from failure of a sufficient comparison. A fresh exact run of the [nine-cost witness data](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/witnesses_k8_9_10.json) with the [pinned canonical and primal engine](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/canonical_k.py) confirmed 129 buyer nodes, 131 cuts, 262 reserve evaluations, a best reserve at zero and exact canonical score one. The ratios and odds were strictly inside their stated rational enclosures.

## Analytic checks

1. **Block geometry and majorant.** Nested first-block thresholds ensure no block crosses the activity boundary. Adjacent first maxima glue at ties with lower acceptance. Every original live price is weakly above its aligned price, so its high weight is no greater than $qW_i$. Explicitly $E_{\rm align}(U_i)/q=U_i-w+G_i=D_i$, and $0<qD_i\le U_i<1$. Consequently $0\le w A U_i/(m'D_i)\le1$ and, at a physical active point, $A U_i/m'>1/T_1$. Comparing the coefficients after expansion gives exactly $-d(1+G_i/D_i)+e_2 w A U_i/(m'D_i)-e_1 w/D_i$. The old polynomial needs not be monotone in odds. Its normalization matches the new numerical coordinates: the inherited [eight-cost polynomial constructor](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/c1_verify_full_k8.py) uses the variables $a_i,s,Y_{i+1}/Y_i,h=w/s$, and the same positive denominator factors, not any constraint tying $j$ to a low atom location.
2. **Conditioning on a shorter seller.** For arguments up to the first removed price, positive maximizing bids ignore every removed atom. The original probability scale multiplies every remaining bid by the same factor; both opt out at zero. The unscaled child-envelope comparison follows by induction on cost cells, using a smaller loss parameter $1-g$ for the conditional seller and the entire original mean in the original recursion. The shorter guarantee bounds all conditional low and high tests by the [finite canonical theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md). The numerator bound then gives the displayed original score cap. Replacing $\rho$ by $\zeta$ and prices by aligned prices is in the upper-bound direction. For instance, $M-\rho M_{\rm low}=(1-\rho)M_{\rm low}+(M-M_{\rm low})$; every retained coefficient is nonnegative, and every removed coefficient is one. This accounts for both the lost top atom and the surplus shorter-support guarantee.
3. **Strict cap and alignment.** At each target the original envelope score is positive, so the positive part in the conditioning bound implies $B_i>0$. Do not treat this cap as a bound on the actual recursion beyond the original target. Freeze it per target, then both the weighted average and the mean term are monotone for the ordered coefficients. A reduction of the live costs adds weight to the greatest capped coefficient; the negative mean term becomes less negative as the gain denominator grows. The low sum is taken at its original valid AM–GM upper formula (or the independently justified clipped variant). Therefore the substitution debits the live weighted sum by precisely the stated bracket. If there is only one live rank, its $G_i$ vanishes; the debit may give no further improvement.
4. **Optional variants.** With all ranks $j+i$ and higher removed, exactly $j+i$ lower atoms remain and the cutoff arguments are strictly below the first removed price by $U_i<C_i\le c_{j+i}$. The same positivity and monotonicity reasoning holds for the cheaper aligned prefix. A valid cap minimum remains positive. A comparison against top-only conditioning needs a matching or stronger certified floor, not an arbitrary replacement. The clipped low optimization writes $\eta_j=\max j y^j(1-y)$; with a positive branch cap its maximizing crossover follows from an increasing power branch and a single-peaked polynomial branch. New polynomial certification using these tighter estimates would require separate arithmetic.

## Light regression results

All three stdlib scripts exited 0 on Python 3.12.16. SHA-256 of LF text:

~~~text
d6e1d6039febfc3e52ba1e0933dd4dc58662185b4d30a80b404dbc289ec2f775  verify_general_inactive_transfer.py
dbfb77de39c5b53f84756e8fc0fe70d65de1e07b7b446372360c64adf3e2946f  verify_general_inactive_prefix_extra.py
33c4a367bc433f0f421c7ba8efd6c6d620b1045c2593fd41e3e2924c4fc92594  audit_general_inactive_transfer.py
~~~

The first producer regression checked 1,962 exact aligned branch comparisons and 5,886 debit/cap grid probes. Its optional extension repeats them and adds 1,962 symbolic prefix-credit comparisons. These are not arbitrary exact canonical envelope replays. The independent regression starts in money coordinates, implements the adverse high cutoff two ways (suffix-block selection and a separate scan of earlier price steps), and checks original versus aligned gains and the same-floor shorter-prefix cap in 383 finite sellers, 502 live targets, and 2,970 argument checks. 42 sellers have a genuine downward alignment and 32 a nonzero inactive cutoff. For these small checks the [unrestricted four-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/four-cost/SHARP.md) supplies a valid floor $g=83/100$ for up to four conditional costs. This independent diagnostic does not execute a universal running-maximum or new simplex cover; the analytical comparison does the work. The old large cubes and nine-cost global minimization were not recomputed.
