# First-tilted scale constraint for a minimizing nine-cost diagonal

On the [nine-cost candidate domain](../ordered-candidate/NINE_CANDIDATE_DOMAIN.md), also assume the independently proved strict rank ordering, so \(a_1\le A/8\). Together with the first-rank floor, \(w=a_1/A\in[1/50,1/8]\). With \(K_{\rm w,9}=44814591370690667/10^{16}\), every minimizing nine-cost equal-profit diagonal then satisfies
\[
 r\ge3A^2/20.
\]
This is a stationary-only exclusion; it does not certify arbitrary points of the nine-cost family or an unrestricted guarantee.

Use the exact analytic first-insertion derivative from the [eight-cost first moment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/99154b2113b3379c800c044d0e3b4bf758f95819/unified-k/eight-lab/first-stationary-moment/FIRST_STATIONARY_MOMENT.md), which is independent of depth. Put \(u=Aw\), \(R=r+u\), \(L=A-u\), and denote by \(H_0\) and \(Q\) the remaining suffix's total weight and inverse survival. The common variance and second-moment inputs now use
\[
 S_2=A^2/8+V,\qquad S_{2,s}=S_2-u^2,\qquad V_s=S_{2,s}-L^2/7 .
\]
Use strong Jensen (the seven-hazard suffix form) and the product relation for the original eight hazards to derive two lower bounds on \(Q\):
\[
 Q\ge \max\{(1-L/7)^{-7}(1+V_s/2+V_s^2/8),
 (1-u)(1-A/8)^{-8}(1+V/2+V^2/8)\}.
\]
The suffix root-weight bound \(h_s\) uses four midpoint rectangles and \(\max(S_{2,s},L^2/7)/(2(R+L)^2)\), giving \(H_0\ge h_s\); the root leaf after the first insertion supplies \(H\ge h_s+u/r\) and \(H'\ge R/r^2\). Recall \(J=1+L-RH_0\) from the telescoping flow identity. The derivative at frozen **actual** odds \(\kappa\) equals
\[
 \frac{RQ}{(1-u)^2}(1+H)+dH'-\kappa J .
\]
At any actual candidate it vanishes because the smooth physical ratio is stationary. Lower the two positive terms with the above bounds, and bound the subtracted term using \(\kappa<K_{\rm w,9}\) and the upper \(J\le1+(L-Rh_s)^+\). Replacing \(\kappa\) by the cap is only a conservative inequality; it is not fixed-cap stationarity. The auxiliary activation and residual clauses use the proven shape, ordinary scalar flow and inverse survival lower values at the same cap. The trapezoid gain factor \(3/7=(8-2)/(2(8-1))\) is the correct root-child prefix bound at eight hazards.

    g++ -std=c++17 -O3 verify_k9_first_stationary_moment.cpp -o verify_k9_first_stationary_moment
    ./verify_k9_first_stationary_moment

Starting box \(A\in[9/25,79/100],r\in[1/50,113/500],V\in[0,13/200],w\in[1/50,1/8]\). Exact necessary-condition mask counts 53, activation 2,686, scalar residual 137, first tilted derivative 2,050, retained target 1,231; 6,156 splits with last split depth 28. Both children of every split are covered. A hole or arithmetic failure cannot return a pass.
