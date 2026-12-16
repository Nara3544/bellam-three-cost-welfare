# Outer affine proof assembly for seven-cost ordered profiles

This note explains the exact outer bounds for the verification assembly. The producing checks cover all 14 selectors by the matrix below and the [separate cell-0 inventory](CELL0-COMPLETE.md). The [coverage audit](CELL0-COVERAGE-AUDIT.md) distinguishes the producer executions, independently inspected logs, and independent source/geometry checks.

## Hypotheses

At \(k=462573/100000\) assume fully active ordered forced posting with six hazards \(a_i\), \(K s\ge d=1/q-1-E\), weighted mean \(t=1-E/A\), and \(s=1-Y_1\). Strict true-score violations may be confined, by audited preceding lemmas, to \(1/125<a_i<1/4,\ 3/8<A<3/4,\ 1/37<s\le t<9/32,\ 3/4<R_i\le1\). Rational endpoints in code are outward rounded and imposed non-strictly, safe for a contradiction. The regular forced score dominates the true score on the active branch. Because each canonical increment grows with the tested parameter, if \(K\le k\) one may test at \(k\); the same activity condition still holds.

At matched first coordinate \(z_1^*=z_1\), equal-profit switch \(s^*=[(1+A)z_1-a_1]/(1-a_1+Az_1)\) obeys \(s\le s^*\le t\). Its diagonal \(V^*=1+A(1-s^*)\) is at least \(V=1+E\). The normalized forced deficit is \(R=(1-F)/(kqV)\). By log-convex tangent theory, the linearized coefficients \(\mu_j\) are explicit rational functions of the comparison a,s*. The goal is \(R\ge0\) or an independently valid true-score exclusion (some later runs include the canonical cap).

## Partition and checks

Hazard contact coordinate intervals (each divided by 256) are \([10,22],[12,26],[14,30],[16,32],[18,34],[18,36]\), matched switch \([19,28]/256\). Exterior cells attempt the first coordinate outside, in lower/upper order. Both boundary faces may overlap with neighboring cells; the diagonal polynomial inequality is valid there by continuity from exterior. Starting hazards lie in \([\lfloor B/125\rfloor/B,1/4]\), matched switch in \([\lfloor B/37\rfloor/B,9/32]\). Only fully contained contact boxes can defer, and no claimed exterior cell replay deferred a box.

* **KKT**: if all \(\mu_j\ge0\), the matched tangent has zero radial contribution and nonnegative order contribution. The already checked diagonal Bernstein function is nonnegative on a closed exterior cell, so use it without loss of interval correlation. Outside-only matches never use its deferred region.
* **Activity**: matched activity \(ks^*+V^*-1/q\ge0\) follows from original activity. Some sources use the AM–GM upper \(q\le(1-A/6)^6\) or monotone lower-corner \(1/q-V^*-ks^*\), which are also necessary. Other activity prunes compare \(s^*\) against an independently enclosed lower actual switch.
* **Spread**: put \(u_j=(Y_{j-1}-Y_j)/V\ge0\) and \(B_j=\sum_{i\ge j}a_i\). Then \(z_i-z_i^*=\sum_{j\ge2}C_{ij}u_j\ge0\), \(T_i\le(1+a_i)(z_i-z_i^*)\), and \(\sum_j B_j u_j\le J\). The \(C_{ij}\) formula and activity budget appear in the tangent checkpoint. Use \(J=b_1(s^*-s_\min)/(V^*[a_1+(1-a_1)s_\min])\), or the weaker expression omitting the divisor \(V^*\), as indicated by source. Thus the negative tangent part loses at most \(J\max_j \sum_i(-\min(\mu_i,0))(1+a_i)C_{ij}/B_j\). A separate rowwise enclosure also uses \(T_i\le(1+a_i)(1-z_i^*)\) and completes a nonnegative square with its \(\beta_i\) Bregman term. Directed interval signs apply to physical boxes; unproved curvature/shape does not eliminate any box.
* **Shift**: fixed or explicitly affine shifted diagonal reference \(s_0\) is allowed because each box retains the same \(a_i\). Require its \(\mu_j\ge0\); use \(R_0+(H_0/b_1)z_{10}\log[z_1^*/z_{10}]\) as a lower bound. The logarithm lies between \(1-z_{10}/z_1^*\) and \(z_1^*/z_{10}-1\). Later sources preserve its first-order dependence by writing \(\log(1+x)=x+\epsilon\) with \(-x^2/[2\min(1,1+x)^2]\le\epsilon\le0\), using an interval remainder. No transcendental numeric function is needed.
* **Arithmetic**: each \(T\) uses independent coordinates \(e_i\in[-1,1]\) shared across every evaluation at the same box, plus a symmetric independent remainder. Product error bounds include all interactions and directed coefficient roundoff. Reciprocal uses the exact identity \(1/(c+w)=1/c-w/c^2+w^2/[c^2(c+w)]\), treating the nonnegative last term as a shifted symmetric interval and using outward dyadic operations. Non-positive denominator, wide range, or fixed-point overflow forces subdivision, never acceptance. A resource guard exits nonzero; every split keeps both children. Deferring precisely a closed permitted contact box preserves all exterior coverage.

## Completed exterior cells

| Cell | Meaning after all earlier coordinates are in range | Source | Calls | Max depth |
|---|---|---|---:|---:|
| 0 | Low first hazard, all matched switches | [Dedicated mixed proof route](CELL0-COMPLETE.md) | 349,397,461 | 40 |
| 1 | \(a_1\ge22/256\), all other hazards and matched switch | verify_outer_affine_v3.cpp 1 | 22,331,075 | 33 |
| 2 | \(a_2\le12/256\), all matched switch | verify_outer_affine_bands.cpp 2 j for j=0,1,2,3,4 | 11,978,157 | 30 |
| 3 | \(a_2\ge26/256\), all ordered switches | six_bregman_modular_extended_candidate.cpp 3, 6D Bregman (SIX-AFFINE-CELL3.md) | 18,888,583 | 36 |
| 4 | \(a_3\le14/256\), all matched switch | verify_outer_affine_v21.cpp 4 | 6,025,725 | 32 |
| 5 | \(a_3\ge30/256\), all matched switch | verify_outer_affine_v14.cpp 5 | 5,857,191 | 33 |
| 6 | \(a_4\le16/256\), all matched switch | verify_outer_affine_v11.cpp 6 (independently cross-checked by v20) | 3,243,511 | 30 |
| 7 | \(a_4\ge32/256\), all matched switch | verify_outer_affine_v11.cpp 7 | 4,545,005 | 32 |
| 8 | \(a_5\le18/256\), all matched switch | verify_outer_affine_slice.cpp 8 j for j=0,1,2,3 | 741,906 | 26 |
| 9 | \(a_5\ge34/256\) | verify_outer_affine_v10.cpp 9 | 2,015,977 | 30 |
| 10 | \(a_6\le18/256\) | verify_outer_affine_v10.cpp 10 | 296,415 | 26 |
| 11 | \(a_6\ge36/256\) | verify_outer_affine_v10.cpp 11 | 925,481 | 28 |
| 12 | \(s^*\le19/256\), all hazards in contact | verify_outer_affine_switch.cpp 12 | 2,205,689 | 24 |
| 13 | \(s^*\ge28/256\), all hazards in contact | verify_outer_affine_switch.cpp 13 | 1,919 | 14 |

For the full reproduction, source identity checks and actual command order, use [SHARP.md](SHARP.md). The total for cell 0 excludes reused dependencies and duplicate attempts. Under hypothesis (D), all omitted wedges are separately excluded as strict violations of the true canonical test, not necessarily as sign-certified regions of the forced deficit.
