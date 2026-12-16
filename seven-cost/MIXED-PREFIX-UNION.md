# Exact containment reuse of four completed 6D proofs inside any 7D cell-0 octant

This note defines the exact prior-prefix reuse underlying the complete cell-0 assembly; [CELL0-COMPLETE](CELL0-COMPLETE.md) gives the producing run inventory. It rests on TWO-EXTREME-MASS for the hazard caps and on the four already completed 6D prefix exact replays below.

`verify_first_hazard_capped_prefix_union.cpp` is the prior capped 7D checker plus the predicate `certifiedSixPrefix`. Build with C++20 and assertions enabled. One-terminal-LF SHA-256 `497d852e3148ca7c5019403d1d3ca043cf94242cb2c29ebd0f2ecf5c21c786ce`. Source and inequality independently checked by structure at 18:11 UTC. Select `0 0 j` for exact original 36-bit octant (j) or `0 1` for upper part. Only root clipping/certified pruning differs from the old full-bounds verifier.

Let $B_{40}=2^{40}$ and $M=\lfloor(\lfloor B_{40}/125\rfloor+B_{40}/4)/2\rfloor=141836999983$. In the old 40-bit solver, widest-axis splitting first bisects a2,a3,a4,a5,a6, all at the same $M$. The needed prefixes are closed products:

| Prefix | Low side(s) | High side(s) | Exact calls | Depth | Inner deferrals |
|---|---|---|---:|---:|---:|
| d00000 | a2,a3,a4,a5,a6 | none | 20,248,837 | 35 | 0 |
| d00001 | a2,a3,a4,a5 | a6 | 20,852,859 | 32 | 0 |
| d00011 | a2,a3,a4 | a5,a6 | 15,515,293 | 39 | 0 |
| d011 | a2 | a3,a4 | 42,496,591 | 38 | 0 |

Each ran `six_bregman_modular_subtrees.cpp 0 d<digits>`, SHA-256 `8fbaa4e1ace3889c07c6f2f402104b5885f7bb7db5a26fff49981d2a84c2cc9c` for the two-terminal-LF producer execution copy and `c5f33327b9df92d0180de39aa25f8ca23796d041edc3af893ed23041a0958ae9` with one terminal LF, exit 0. The first two together place no restriction on a6, and the others retain unrestricted dimensions as appropriate. In every case a1 lies in the full first-hazard cell 0 and actual ordered switches are unrestricted. Replays independently audited and logged in OUTER-AFFINE.

For a 36-bit proof subbox, check dyadic endpoint containment in those conditions by multiplying the integer endpoint by exactly 16 before comparing with $M$; use respective upper bound for low side and lower bound for high side. A physical counterexample already has each actual $a_i>1/125$, so the tiny difference between outward lower endpoints of the two scales cannot bypass membership in the old box. Every box accepted by the predicate is covered in its entirety for relevant physical points, and a box merely crossing an old midpoint is not accepted. No rounded partition interface is spliced across scales. Together with the prior exact threshold caps, the new verifier certifies the same true-canonical-exterior conclusion on its selected octant if it exits 0 with zero inner deferral. A cap, early stop, progress count, or tiny unresolved box is not acceptance.

The optional aligned variant `verify_first_hazard_capped_prefix_aligned.cpp` with hash `a26c39cf60dd57bfae120cb96b1e2609a57978c8a2344f4074b92c93994ea104` moves the exact $M$ constant to file scope and additionally splits at $\lfloor M/16\rfloor$ and $\lceil M/16\rceil$ in each of the five coordinates before further processing. Both children of every split are checked; the one-tick straddling strips are not omitted. This is a change in search schedule only, independent of the gate acceptances. No exact replay outcome claimed for this variant yet.

### Bounded proof slices after cloud connection refresh

The checker `verify_first_hazard_capped_switch_slices.cpp` (source SHA-256 with a single terminal LF `efa7a65ff83fccea5c620d2bc87537961ca7c5fdbd0f57be843e79f7d7754aff`) retains the aligned verifier and adds an optional fourth selector. For `0 0 j b` where $b=0,\ldots,5$, pair adjacent endpoints from
$$
[\lfloor B/37\rfloor,14B/256,18B/256,22B/256,27B/256,39B/256,9B/32]
$$
on the scale $B=2^{36}$ for the matched switch. All first-hazard and other bounds are exactly the corresponding prior octant. The six intervals retain the entire original closed matched switch range and share exact endpoints. All six successes are required to certify one octant; a partial count never qualifies. Mixed exact proof routes can reuse the older uncapped completed octants 1,5,6,7 from OUTER-AFFINE. For narrow high-switch slices, activity, upper canonical cap and the four old exact 6D leaves apply exactly as before. No other mathematics changes.

All accepted terminal outputs for the chosen switch-sliced route are documented in [CELL0-COMPLETE](CELL0-COMPLETE.md), and the exact domain composition and source provenance were checked independently in [CELL0-COVERAGE-AUDIT](CELL0-COVERAGE-AUDIT.md). The unsliced capped-prefix variants describe equivalent geometric shortcuts; they are not additional successful run requirements.
