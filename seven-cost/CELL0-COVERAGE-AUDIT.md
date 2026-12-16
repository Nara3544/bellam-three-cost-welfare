# Independent cell-0 mixed coverage audit

**Status.** Exact geometry and mathematical-source assembly were independently audited. New complete raw records replace both older informal observations. This audit did not duplicate all producing computations.

## First-exit and exact roots

The 14 outer selectors are the two sides of each of the seven coordinates in order $a_1,\dots,a_6,s^*$. A selector retains earlier coordinates inside the contact box, fixes its own coordinate to its entire low or high closed tail, and leaves all later coordinates unconstrained beyond existing physical ranges. Such roots, together with the closed contact box, cover all physical points. Independence of first-exit selectors does not require them to be disjoint at their endpoints.

Cell 0 is the low $a_1$ tail. In $B=2^{36}$ ticks, its lower octants use adjacent edges
$$
(549755813,749471792,949187771,1148903751,1348619730,
1548335709,1748051689,1947767668,2147483648).
$$
The first tick is $\lfloor B/125\rfloor$, and the last is exactly $B/32$. The already passed upper part $[B/32,10B/256]$ completes the first-coordinate range. All unexamined lower-bound tails in these boxes are outward, so no true strict-failure point is lost.

The exact source **verify_first_hazard_capped_switch_slices.cpp** differs from the previously audited aligned source only by argument handling, replacing the last coordinate's root range on a sliced call, and printing the root before search. SHA-256 with exactly one terminal LF is efa7a65ff83fccea5c620d2bc87537961ca7c5fdbd0f57be843e79f7d7754aff. Its six matched-switch slabs use adjoining closed edges in $B$ ticks:
$$
(1857283155,3758096384,4831838208,5905580032,7247757312,
10468982784,19327352832).
$$
These are exactly $\lfloor B/37\rfloor$, $(14,18,22,27,39)B/256$, and $9B/32$. The saved C++ prints the octant number, slab number and all seven exact root intervals before search. It returns nonzero on a failed recursive proof. The clean producer terminal result requires output PASS, actual exit 0, full intended root match, and no contact deferral. A progress count is not a terminal witness.

Selected route: the whole upper part, whole uncapped 6, 7, and six switch slices in each capped octant 0, 1, 2, 3, 4, 5. All roots share the exact prescribed octant edges and outward switch endpoints. The cap $15/64$ on the last five coordinates follows for all capped octants from their upper first-hazard bound $\lfloor B/36\rfloor/B$ and independently replayed **verify_two_extreme_mass_multiple.py** (one-LF SHA-256 80ac398301aab064f0364275850ff687ee7edb3c9f7dc31fda36dc7d4557cdbc). This is a true-strict-failure cap, not a uniform forced-deficit sign result.

## Exact 6D reuse and source provenance

The sliced verifier uses exact containment in four previous successful **uncapped** 6D prefix roots, not a splice of low endpoints from different arithmetic grids. Compute $M=\lfloor(\lfloor 2^{40}/125\rfloor+2^{40}/4)/2\rfloor=141836999983$. The underlying prefix root first bisects $a_2,a_3,a_4,a_5,a_6$ at that same value. Prefixes d00000 and d00001 together are low $a_2,a_3,a_4,a_5$; d00011 is low $a_2,a_3,a_4$ and high $a_5,a_6$; d011 is low $a_2$ and high $a_3,a_4$. All root endpoints not constrained by these decisions are the ordinary 6D outward bounds. In particular the first coordinate spans the full low-$a_1$ selector. Since a physical strict failure has every $a_i>1/125$, outward rounding differences on the two grids cannot make it miss the old root. All bounds are closed. For any 7D subbox an upper endpoint must satisfy $16u\le M$ for a low side, or a lower endpoint $16\ell\ge M$ for a high side. A box crossing $M/16$ without containment is **not** discarded. The aligned splits at $8864812498$ and $8864812499$ in $2^{36}$ ticks retain the one-tick crossing strip as an ordinary checked child, as well as both adjoining boxes.

The historical **execution** source digest of the four 6D prefixes is 8fbaa4e1ace3889c07c6f2f402104b5885f7bb7db5a26fff49981d2a84c2cc9c, with two terminal LFs. The exact saved **six_bregman_modular_subtrees.cpp** with one terminal LF hashes to c5f33327b9df92d0180de39aa25f8ca23796d041edc3af893ed23041a0958ae9. I computed both independently; no nonwhitespace change is used. All four logged producer runs exited 0, with 20,248,837; 20,852,859; 15,515,293; and 42,496,591 calls, depths 35,32,39,38, and zero inner deferrals. The failed earlier full/prefix runs and the optional new capped 6D source are **not** prerequisites of this route. The partial traversal of aborted d1 is not credited.

## Directed rounding revisions

The seven-cost mass/floor estimates use a positive upper rounded $C=k+1$. Multiplying $C$ by a possibly negative intercept bound needs the signed correction (zero clamp, or exact-sign test) documented in TWO-EXTREME-MASS-AUDIT and FLOOR-AUDIT. For the final assembly use **verify_mass_signed.py** (one-LF SHA-256 9f522e6e35790ccdb0d0b2cb243296005d1b3e4dec6330112d3eb9f63203d451), with unchanged exact mass replay counts. Preserve **verify_mass.py**, 65467e64c9f07a3e2ccdc3b1badac76902cbd6656b248911272402fb23ead2ba, as a historical source, not the primary replay. Keep the revised **verify_floor.py**, 475f010fffd35b12db42d798a656e139b68d0bb768e6fdaec3f176f44b77044b, and **verify_floor_125.py**, 91297babd00555a11a102e01dc0a93ecd84109e59825ef66f6dfa1101501e4b1, in the primary manifest; the old hashes a76485a655fa9159be2d471a652a52aa4c33ada012da8e933499ab189d188a0e and c5fef3b108384053b62083ed38287ce405c1323dedada8ee4fa90f7c59c2e318 are for the historical unclamped sources only. The author and independent arithmetic audit confirmed both updated counts and endpoint checks. The revised scripts certify the same necessary domains; their separate old hashes must not be assigned to the new files.

All 45 primary and supporting program entries in SOURCE-SHA256.txt were rehashed independently, with a single terminal LF and no other normalization; all matched. This is source integrity, not an execution claim.

## Terminal coverage and correctness of the equality corollaries

See the [terminal inventory](CELL0-COMPLETE.md). I inspected the raw producer logs for all 36 selected capped slices, all four 6D prerequisites, full uncapped O6, and any selected new full uncapped O1 or O5. The independent parsers match source identity, exact selector/printed box, PASS, zero deferral, and immediate exit-0 evidence in the same run segment. Full uncapped C++ computes its closed root from the original driver and does not print it; the exact command and source establish root identity. The complete cell 0 has 349,397,461 calls and depth 40, excluding prerequisites and unsuccessful or duplicate attempts. Upper and O7 were directly observed at production, with relevant stdout fields recorded, but original raw PTY logs did not survive. No independent duplicate run or guessing of unrecorded historical compile options is claimed.

Uncapped octant source normalized SHA-256 4912bf062baac0291b8f637eda5ff871523aaa386107f55b17be482b60d997b5; two-LF execution copy afd80962a0bbadb511e821c87e4d6f04e514c7434acaebc05fca337595a98080; observed binary 6cf3fd1f2175a2b823488361e19e0f855a3e42457cf1f89bf3e456ea80665678. Upper source normalized 8df15b84346e32bb75ab84ee1ccd41e1aa1a145fee438c5ec33e74e63c6b4724; two-LF execution 978893b41e013bdb1be84b740e77691f56fc8263148c34091f55c4b57590810d; observed binary f693e058ee5800b21c1434aa264c7e008a9aba715609485a5bb266f9fbb18757. The bundled fresh metadata and hashed sources distinguish source/math audit from actually re-running searches.

Old informal workload counts 14,229,058 and 10,778,717 for O1/O5 are not evidence and not included. The original source/run provenance could not be established; a new run exceeding the old count was not a failing box. Complete fresh evidence now supersedes both old observations.

For classification, the canonical value test first bounds the through-top prefix from the strictly larger six-cost guarantee. The inactivity and bypass lemmas therefore cover every nonordered strict failure before using (D). The matched outer result is used only for true strict failures (including every capped wedge), then the inner tangent supplies the physical switch and ratio intervals. The true local ascent is taken on its closed active set. At a diagonal the raw recursion telescopes exactly through the positive threshold tree: $1-J=B-KL$. Thus at $K=K_D$ there is no strict failure, independently of where the final diagonal lies within its certified set.

For equality, every tight high type is turned into a same-profile strict failure by testing $K'>K_D$ inside the certified bracket. The prefix increment is at least $K'-K_D$ wherever its old value is positive, while no missed-cost cutoff depends on $K$. Hence none of the equality cases slips through the strict outer tests or the new true-score cap. Taking $K'\downarrow K_D$ gives the **closed** active constraint and coarse physical box required by LOCAL. Its strict ascent for any nondiagonal point, together with $B-K_DL\ge0$ on all diagonals, forces equal profits and then equality in the family minimum. The interval Hessian and auxiliary family certificates cover its open domain and prove a unique minimizing parameter point. The separate rational strict-activation comparison at that point was replayed with integer arithmetic:
$$
 d_{\max}<1/4 < (231/50)(1-x_{\max}).
$$
The approximations of the outer quantities are $0.2309050$ and $0.4003797$; these decimals are not used as bounds. The canonical prefix is strictly increasing from the first activation through $c_5$ by the original one-step formula and LOCAL §2. This verifies both hypotheses of UNIQUE-BUYER, not merely one selected high-type tolerance. It gives 33 distinct values in the unique adverse worst buyer; uniqueness of the whole pair is up to positive common rescaling. The compactness-plus-buyer perturbation argument in SHARP-BUYER-SUPPORT is a separate statement about infima under all well-defined tie choices, not universal attainment.

The classification audit is based on these exact math dependencies at repository commit 97380476d65f0276b0e2b08d167f9cf424da9402, especially the finite witness theorem, ADJACENT, UNIQUE-BUYER and SHARP-BUYER-SUPPORT. It does not infer external peer review, a Lean theorem, or a result for eight or more costs.


The two auxiliary family audits, audit_tensor.py and audit_physical.py, were independently re-executed from the archived exact sources on 2026-12-16 at 19:50 UTC. Exit 0: six tensor probes, eight physical tree evaluations, exact 50-digit bracket and the same two seven-pivot Schur margins. These are additional lightweight cross-checks, not duplicate exterior searches.
