# Five costs: exact localization of every potential violation

This argument uses §§1–4 of [the preliminary five-cost bound](LOWER.md). It certifies an **outer reduction**, not the local argument. All costs, masses, thresholds, normalized gains and canonical prefixes use the notation of that note.

Fix K₊=490502/100000. For every K∈[24/5,K₊], any violation of (1) must have all four thresholds active, no bypass, and parameters in the box

(a₁,a₂,a₃,a₄,s) ∈ [1/16,1/8] × [1/16,3/16]³ × [1/16,1/8],
R_i=Y_{i+1}/Y_i ∈ [63/64,1]  for i=1,2,3.                              (6)

For a fixed seller and high test value, n_K is nondecreasing in K by induction in the canonical recursion (the thresholds do not depend on K). The cap n_K≤K+1 from the conditional four-cost guarantee remains valid throughout this interval, since K₊/(1+K₊)<γ₄. It suffices to exclude (1) violations outside the box at K₊; if raising K activates additional thresholds, the geometric coordinates of the fully active case are still set by the same high buyer. More precisely, the shared conclusion about **activity at the original K** follows separately below.

## 1. Inactive and bypassed terms

If the original K has j≥1 inactive terms and a nonempty active suffix, repeat §§2–3 of the preliminary bound on this exact suffix. All steps remain valid using K₊ instead of K in the right-hand *upper estimates* for the low costs and the other shading coefficients. In particular n_K(c) is bounded by (3) with K₊, after reducing M to M′. The condition E(s)/q > M/(Kq) implies E(s)/q > M′/(K₊q). The original high contributions of the omitted j costs are zero and remain omitted. We require only (5) evaluated at K₊ for r=1,2,3. The checker verifies these three polynomials on the full cubes.

If all terms are active but at least one block bypasses a cost, retain one adjacent pair l,l+1 (l=1,2,3) inside a common block. After alignment Y_{l+1}=Y_l. Keep the threshold of term l+1 at U_l rather than U_{l+1}; this is still no earlier than its original threshold. Every other threshold is bounded by U_i as before. Use the coarse bound K₊+1 on all shading coefficients. In the r=4 polynomial of §4 this is exactly substitution of Y_{l+1}=Y_l and replacement of (D_{l+1},G_{l+1}) by (D_l,G_l), with weights W_i unchanged. These are three further certified cubes, including ties and arbitrary additional bypasses.

## 2. All active, no bypass

Here the profits are already ordered, Y₁=1−s≥Y₂≥Y₃≥Y₄>0, q=F₀, and there is no low positive cost before s. Work at K₊=k/t. Let H be the forced majorant of §2 of the preliminary bound at this parameter. As n_K(s)>0, we have K₊s>M/q and H(c₁),H(c₂)>0. Use upper shading coefficients min{H(c_i),K₊+1} for i=1,2 and K₊+1 for i=3,4. These are nondecreasing, so their weighted-average expression evaluated at U_i majorizes the running maximum, as in §3. **Only after evaluation** drop the two caps to obtain a (possibly weaker) upper bound.

Write normalized gains at U_i or c_i respectively, for j<i, as

g_{ij} = a_j [Y_j−Y_i ∏_{j<l<i}(1−a_l)],   h_{ij} = a_j [Y_j−Y_i ∏_{j<l≤i}(1−a_l)].

Their row sums are G_i and G_i⁺=G_i+a_i(1−P_{i−1})Y_i; E(c_i)/q=D_i⁺=D_i+a_iY_i. Define d_i=t q [(K₊+1)−H(c_i)] for i=1,2. The majorant recursion gives

d_i = {t(q D_i⁺ + M)−q(k+t)G_i⁺ + ∑_{j<i} h_{ij}d_j}/D_i⁺.

Consequently a sufficient condition for (1) is

t−q k S + ∑_i (W_i/D_i)[t M−q(k+t)G_i+∑_{j<i, j≤2} g_{ij}d_j] ≥ 0.       (7)

Multiply (7) by D₁⁺ D₂⁺ ∏D_i; all are positive in the physical domain. In the checker, den is the product of D_i⁺ introduced so far and ds holds den times the d_i already formed. This last polynomial is checked outside (6). The additional shortcut q(1−s)∑a_i ≤ 169/1000 suffices directly in (1), since n_K≤K₊+1 and 169(K₊+1)/1000<1. The checker uses q≤∏(1−lower(a_i)), a_i≤upper(a_i), and s≥lower(s). No coefficient shortcut is needed on a box where this physical bound applies.

## 3. Certified partition

Run python verify_localization.py with Python 3.9+ and NumPy. The checker reconstructs all seven polynomials and uses the same Bernstein scheme as in the preliminary bound, now scaled and rounded down to absolute values at most 2^62. Intermediate pair sums lie between −2^63 and 2^63−2 (the negative endpoint is valid signed 64-bit). Division by two is rounded down. All cell endpoints are exact dyadics on a grid of 2^32 units per coordinate; the checker raises if any subdivision would exceed that grid.

For the ordered case, successively bisect profit ratios 1,2,3 in that order for six rounds, keeping both children but applying the next such split only to the last right child. Only the final rightmost cell is contained in the required ratio box [63/64,1]³. In each ratio cell, certify every Bernstein index in the three ratio directions as a polynomial in the other five parameters. For the last cell only, boxes wholly contained in the five remaining intervals of (6) are deferred to the local proof. Although the five-dimensional subdivisions can differ by Bernstein index, the physical shortcut and the exception (6) do not depend on the index. Thus at any point not already settled by that shortcut or deferred to (6), all the Bernstein coefficient polynomials are certified nonnegative. This is enough for (7).

Certified leaves by r=1,2,3: 32, 80, 273. Certified leaves for bypass pairs l=1,2,3: 1174, 1397, 1782. Ordered case: 63132 certified leaves and 60 deferred coefficient boxes, each contained in (6). No sharp equality follows from this checker alone.


[Standalone localization checker](verify_localization.py).
