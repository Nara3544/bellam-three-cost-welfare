# Ordered nine-cost diagonals: staged exterior covers

**Scope.** The selected closed top-hazard strips below are verified at the nine-cost witness comparison. They exclude a global minimizing equal-profit diagonal in such a strip or route it into the published local stationary isolator. Bands not in the table are unresolved here. This is not an unrestricted lower bound or a claim of global nine-cost diagonal exactness.

Use the [ordered necessary candidate domain](https://github.com/Nara3544/bellam-three-cost-welfare/blob/effdbccd7b8d0dafa39746ad0fa9db693990e5d7/unified-k/nine-lab/ordered-candidate/README.md) and [tilted stationary radius floor](https://github.com/Nara3544/bellam-three-cost-welfare/blob/6ad45c6e3a1de5afcff76f1ed47303bb2372ab78/unified-k/nine-lab/first-stationary-moment/NINE_FIRST_STATIONARY_MOMENT.md). The exact feasible nine-cost witness \(\kappa<K_{\rm w}\) and interior attainment make every minimizing diagonal stationary at its own, unknown odds. The fixed comparison \(K_{\rm w}=44814591370690667/10^{16}\) is a **value inequality**, not a derivative premise. The proven [unrestricted continuous lower guarantee](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/global/README.md) has odds exceeding 4, hence throughout the derivative tests the actual odds lie in \([4,K_{\rm w}]\). The upper bound \(a_i<3/10\), total \(A\in[.36,.79]\), ranking and first-rank floor \(a_1>A/50\) justify the global selector minima \(a_i\ge9/1250\) and \(a_8\ge9/200\).

## Directed tree and stationary pruning

The normalized positive \(Q=1/q\), \(C=(1+r)Q\), \(d=(1+r)(Q-1)-A\), loss \(G>0\), and nonroot weight \(H\) follow the [true radial family](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). Every candidate must have \(D_{K_{\rm w}}=C+dH-K_{\rm w}G<0\), and \(d<K_{\rm w}r\) by strict activation. Geometry intersects each coordinate with proven necessary prefix-sum, suffix-sum and order bounds. The sharper inverse survival conditions on the two highest hazards. For the remaining six hazards with sum \(T\) use \((1-T/6)^{-6}(1+V/2+V^2/8)\) where \(V\) is the certified lower bound on their variance sum from their pairwise endpoint gaps divided by 6. This is the same strong log-concavity coefficient as the eight-cost proof.

Using the scalar prefix gain bound with seven lower inputs gives effective coefficient \(3/7\) in the upper trapezoid integral (four panels hence coded \(3/56\)). Directed root-weight midpoint lower estimates use \(m=8\) and the exact finite left gap in the root sum; the candidate exclusion rearranges \(D_K\) before inserting \(G_{\rm hi}\), using positive \(K-d/(r+A)\). All predicates preserve the actual candidate if an optional denominator fails.

Beyond the cheap scalar region, the [signed coupled value/radial slope](STABLE_RADIAL_PAIR.md) yields \(D_K(r_0)\) and \(D_K'(r_0)\) on a common normalized hazard Taylor box. The polynomial model and its norm-based reciprocal remainder are unchanged from the audited eight-cost method. For its diagonal-dominance lower bound, use each curvature's exact dyadic **lower point** \(c=\mathrm{lo}(\mathrm{curv}_i)\) and the slope's exact upper magnitude \(g\). After allocating cross magnitudes via \(2|x_i x_j|\le x_i^2+x_j^2\), minimize \(c x_i^2-g|x_i|\) on \([-1,1]\). The interior lower value \(-g^2/(4c)\) applies exactly when \(c>0\) and \(g<2c\); otherwise the lower value is \(c-g\). The implementation comparison to the lower endpoint of `two*curv` equals comparison to exactly \(2c\) on the dyadic grid, so overlapping curvature enclosures do not change which of these safe scalar lower bounds is used. Every branch checks the resulting lower endpoint only. The positive-pole upper cutoff for a **fixed comparison** value may be sharpened by the residue lower envelope plus the exact linear positive-gain bound \(g_j(p)\ge a_j P_m/P_j\,(p-p_j)^+\), as in the central k8 proof. The cheaper first-order value bound instead uses the unconditional simple pole cutoff. When the code tests stationarity, it evaluates the radial derivative across the **full actual odds interval** and reverts to this same simple pole cutoff which is uniform in positive K. Sign bracketing uses the unique zero of \(D_\kappa'\) for each fixed hazard vector and \(\kappa>0\) and the separate signed one-anchor bracket; these bounds neither presume a sign at an approximate numerical anchor nor transfer stationarity to \(K_{\rm w}\).

The true highest-hazard score is strictly convex at each fixed lower prefix and scale. Its exact derivative at an endpoint of the highest-hazard interval can additionally exclude a stationary highest hazard, if it has strict positive sign on the left or negative sign on the right for all admitted actual odds and radial coordinates. No fixed-cap derivative is used here. The optional local lower-odds bootstrap is sound by the pointwise positivity of the actual residual at the trial lower value, as in local capture; a failed trial does not exclude any odds.

A capture leaf lies entirely within the known radius \(\lfloor 2^{42}/32\rfloor/2^{42}\) of the transformed dyadic center in **all** eight hazards and \(r\) after outward radial bounds, so [the proven wider capture theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c0eb9b1e92b56bb90c2f69283b621e3ed784dd59/unified-k/nine-lab/local-capture-wide/NINE_CAPTURE.md) puts every eligible stationary point from this leaf into the [published local isolation box](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b7b5afb47cb86fa9de8e0b3429dea624c6719ee7/unified-k/nine-lab/local-sharp/NINE_LOCAL.md). Every counted leaf is therefore either a mathematical contradiction or a valid capture. Both closed binary descendants are always checked. Neither numerical guesses nor a reported model failure can supply a proof.

## Replay

~~~sh
g++ -std=c++17 -O3 verify_nine_stable_through090.cpp -o verify_nine_stable
for branch in 0 1 2 3 4 5 6 7; do
  ./verify_nine_stable "$branch" || exit $?
done
~~~

| Branch | Closed top-hazard slice in units of \(1/1000\) | Geometry | Activation | Scalar | First order | Taylor | Stationary | Capture | Splits | Split depth |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 45–62 | 5 | 0 | 0 | 6 | 470 | 0 | 0 | 480 | 13 |
| 1 | 62–70 | 0 | 0 | 0 | 6 | 2267 | 0 | 64 | 2336 | 16 |
| 2 | 70–73 | 0 | 0 | 0 | 7 | 1906 | 0 | 169 | 2081 | 16 |
| 3 | 73–79 | 0 | 0 | 0 | 137 | 7163 | 0 | 1007 | 8306 | 20 |
| 4 | 79–83 | 0 | 0 | 0 | 280 | 7228 | 0 | 1273 | 8780 | 20 |
| 5 | 83–86 | 0 | 0 | 0 | 778 | 9594 | 0 | 1914 | 12285 | 20 |
| 6 | 86–88 | 0 | 0 | 0 | 1457 | 11650 | 0 | 2118 | 15224 | 22 |
| 7 | 88–90 | 0 | 0 | 0 | 2318 | 13268 | 0 | 1986 | 17571 | 22 |

The last two selectors change the heuristic radius-anchor threshold from width \(1/200\) to \(1/150\); every candidate bound still runs the same exact radial evaluation at the proposed anchor. Exact constraints do not yet show where all minimizing diagonal top hazards lie. Off-diagonal exclusions and cases above this range require separate proofs.

The guarded C++ source SHA-256 is `d42f468ba173d8ed5caac882cc114060a3969e92d700d0410d74dfac8bc29d44`. The width split rule and all counts in the table refer to that guarded source; safeguarded count checking changes no accepted geometry.
