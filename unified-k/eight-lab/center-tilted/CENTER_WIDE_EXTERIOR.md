# CENTER 16-fold wider prefix exclusion

At the CENTER rational first-five prefix \(p_0=(476,598,692,761,813)/10000\), a hypothetical global minimizing eight-cost equal-profit diagonal with welfare below \(204903/250000\) cannot have \(\|p-p_0\|_\infty\le1/1250\). This is sixteen times the prefix radius in the earlier CENTER exclusion. It is not a value bound at every exterior point or an exclusion of any prefixes outside this box.

The original three-inner Hessian certificate applies at exactly this outer width. First use the separate [affine local-cube proof](CENTER_TILTED_LOCAL.md) to establish \(F>2/10^6\) on the original inner cube \(\|y-y_0\|_\infty\le3/100\) throughout the widened outer box. As before \(F=G(\mathcal K-K_*)\), \(G>0\) for every true candidate, \(K_*=204903/45097\), and \(y=(u,b,r)\) is the transformed final-two-hazard/scale coordinate.

For the rest of the necessary inner domain, use exactly the candidate bounds and own-odds derivative test of THREE_INNER_EXTERIOR. The only algorithmic change is to split each of the first-five enclosing intervals once at its dyadic midpoint before calling the ordinary inner checker. This gives \(2^5=32\) closed outer cells; endpoints may overlap but no point lies in a gap. Each outer cell starts with the full original closed necessary Cartesian inner region (using the global lower bound on \(a_5\) of the widened box). The inner checker subdivides only \((u,b,r)\) and uses the same impossibility, inward-rounded local-cube, pointwise positive-odds, and strictly nonzero own-odds-gradient gates. Nothing is assumed about the signs of derivatives of the fixed-odds residual on the exterior.

This excludes any below-target minimizing profile at one of these prefixes, since it would lie in a covered eight-dimensional product cell and violate that cell's gate. The necessary ordering is only \(a_5\le a_6\le a_7\) (1-based), as in the original proof. Points outside the prefix range, off-diagonal sellers, and the sharp eight-cost guarantee are not settled by this screen.

## Replay and prerequisites

First replay the existing THREE_INNER_PROJECTION Hessian checker, then `verify_center_tilted_local.cpp`. Last run:

    g++ -std=c++17 -O3 verify_center_wide_exterior.cpp -o verify_center_wide_exterior
    ./verify_center_wide_exterior

Expected totals: 32 outer cells, 14,510 impossible, 3,548 already local, 494 positive odds, 65,895 nonstationary own odds, 84,415 inner splits, maximum inner depth 25. The count of inner leaves is 84,447 (the number of roots plus inner splits). The 31 initial outer splits are separate. Arithmetic, decisions and final count checks are exact.
