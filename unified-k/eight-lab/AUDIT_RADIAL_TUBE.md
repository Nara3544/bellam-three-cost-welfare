# AUDIT_RADIAL_TUBE

## Verdict

**PASS WITH OBJECTIONS; conditional on the cited analytic dependencies.** I found no mathematical counterexample, no sign reversal, no gap in the closed-`t` coverage, and no mismatch between the note, the saved JSON artifact, and the recorded logs in the requested areas.

This is not a fully independent re-proof. The saved-artifact verifier imports the same local proof routines as the constructor, and the welfare conclusion still relies on the global tangent identity/inequality, the canonical-tree theorem, and TRUE-RADIAL's unique-minimizer theorem. Those dependencies are identified explicitly below.

Scope audited:

- [RADIAL_TUBE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/RADIAL_TUBE.md)
- [radial_tube_main.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_main.py)
- [radial_tube_verify.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_verify.py)
- [radial_tube_results.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_results.json)
- [radial_tube_run.log](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_run.log)
- [radial_tube_verify.log](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_verify.log)

No git or delegation was used. The constructor was not run. This audit file is the only file I wrote in the target directory.

## 1. Prescribed replay actually executed

Environment: Python 3.9.6, assertions enabled, one process.

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab
python3 -B radial_tube_verify.py
```

Result: exit status 0; all ten `VERIFY BOX` lines printed; elapsed 137.15 seconds. The final lines were:

```text
VERIFY PASS: exact geometry, containment, Taylor floors, Q>0, and uniform X signs for all 10 boxes
VERIFY PASS: all-scale seven-hazard tube radius 1/100000 on [0,1]
RAW_SHA256 b8a56a6a77de32ca7699b4b85b595451152b8c50239c9ba54d295165517e8ea5
PROOF_SHA256 cca3024ad4e145cc8e59ce77f3ea7e77afc7d512ad7c1ad9775d40c4a0a54155
elapsed=137.15s
```

These are exactly the raw and canonical proof hashes recorded in the note. I also recomputed both hashes directly from the JSON with a separate short hashlib script; they matched. The existing logs record earlier constructor/verifier runs of 147.98 and 135.76 seconds. Timing is diagnostic only.

## 2. Order-three fallback

**Finding: pass.** The fallback is explicit in both code and artifact.

- [radial_tube_main.py:70](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_main.py:70) tries orders `(2,3,4,5)`, appends every attempt, and returns only when `floor > 0` at line 112. A negative order-two floor is not treated as a pass.
- Box 0 has exactly two recorded attempts:
  1. order 2, `cube_aware_quadratic`, best test `d_r8exact`, floor `-4.4437675655351065e-09`;
  2. order 3, `original_orthant_quadratic_floor`, floor `+6.712286760952219e-10`.
- The note's explanation that the order-two remainder caused the failure is correct. Before remainder subtraction, the best order-two bound is `+9.608308577874554e-10`; the exact remainder is approximately `5.404598423322561e-09`, giving the negative floor above. The order-three remainder is approximately `5.83009933458237e-11`.
- Boxes 1 through 9 each have one recorded order-two attempt with a positive floor and selected order 2. The smallest selected floor is box 1's `+4.623511174355862e-10`, as stated in the note.

I also inspected [diag_taylor_dag.py:66](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_taylor_dag.py:66) and [diag_taylor_dag.py:104](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_taylor_dag.py:104). The product remainder bounds omitted retained-product tails and cross terms; the higher-order orthant debit bounds each negative monomial by averaged pair products; exact Schur completion gives a lower bound over the orthant; and the uniform DAG error is subtracted afterward. I found no sign or double-counting error in that path. The order-two cube-aware tests in [diag_taylor_cover.py:115](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_taylor_cover.py:115) are also sufficient lower bounds, including the PD-free DD relaxation.

## 3. Radial signs and endpoint orientation

**Finding: pass.** The potentially confusing `high_x`/`low_x` names are oriented correctly.

For each box, define:

```text
r_L = r_at_x_high = (1-x_k^+)/x_k^+   (the smaller radius)
r_U = r_at_x_low  = (1-x_k^-)/x_k^-   (the larger radius)
```

The constructor requires `X(H_k,r_L) < 0` and `X(H_k,r_U) > 0` at [radial_tube_main.py:170](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_main.py:170). The artifact and fresh replay satisfy those strict signs for every box. The displayed positive margins `-hi X(r_L)` and `lo X(r_U)` match the note's table.

| k | selected order | floor N_T | lower Q_T | -hi X(r_L) | lo X(r_U) |
|---:|---:|---:|---:|---:|---:|
| 0 | 3 | +6.712286760952e-10 | 7.731059589974e-4 | 1.230431153424e-2 | 1.258815023819e-2 |
| 1 | 2 | +4.623511174356e-10 | 7.578383260997e-4 | 1.199254158736e-2 | 1.284477021778e-2 |
| 2 | 2 | +3.023117992983e-8 | 7.428383213207e-4 | 1.175145730338e-2 | 1.303192560352e-2 |
| 3 | 2 | +8.227677856432e-8 | 7.281018440349e-4 | 1.158140332006e-2 | 1.314926433118e-2 |
| 4 | 2 | +1.525981332199e-7 | 7.136248473957e-4 | 1.148273171919e-2 | 1.319642688507e-2 |
| 5 | 2 | +2.395343097942e-7 | 6.994033377505e-4 | 1.145580223116e-2 | 1.317304609456e-2 |
| 6 | 2 | +3.426943586354e-7 | 6.854333740609e-4 | 1.150098244587e-2 | 1.307874692510e-2 |
| 7 | 2 | +4.612789372650e-7 | 6.717110673278e-4 | 1.161864802758e-2 | 1.291314626356e-2 |
| 8 | 2 | +5.933656151667e-7 | 6.582325800214e-4 | 1.180918293820e-2 | 1.267585269767e-2 |
| 9 | 2 | +7.390386003759e-7 | 6.449941255163e-4 | 1.207297966447e-2 | 1.236646628959e-2 |

The implementation seam in [diag_radial_bracket.py:401](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_radial_bracket.py:401) is consistent with its documentation: direct outward evaluation is intersected with a centered mean-value enclosure; hazard gradients are propagated separately from tightened values; and [interval_sign](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_radial_bracket.py:474) returns `-1` only for a strictly negative upper endpoint and `+1` only for a strictly positive lower endpoint.

Additional audit diagnostics, not substitutes for the uniform proof:

- `python3 -B diag_radial_bracket.py identities` exited 0 in 3.62 seconds. It cross-checked the flow against the older components recursion, radial and hazard AD, `E_r=-X/G`, and an independent Hessian-AD calculation.
- I evaluated all 128 hazard corners at both radii for every box: 2,560 exact `point_flow` evaluations in 62.23 seconds. Every value lay inside its recorded outward interval and had the required strict sign. Corner sampling is only a diagnostic; the proof remains the uniform direct/mean enclosure.

## 4. All-scale quantifiers and closed-segment coverage

**Finding: the quantifier chain is valid, conditional on TRUE-RADIAL and the global tangent chain.**

For any claimed point, choose any `k` with `t in I_k`; closed-interval overlap makes the choice nonunique at nine endpoints but does not create a gap.

1. The hazard radius is `eta=1/100000`, the interval half-length is `h=1/20`, and `R_{k,i}=eta+h|Delta_i|`. For affine `gamma`, the maximum absolute deviation on a closed interval occurs at an endpoint. Thus every hazard vector within `eta` of `a(t)` lies in `H_k`.
2. `H_k` is strictly inside `(0,1)^7`, so TRUE-RADIAL applies to each fixed hazard vector and supplies one global radial minimizer `r_0(a)`.
3. Strict uniform signs give `r_L < r_0(a) < r_U`: negative `K'` before the unique minimum and positive `K'` after it.
4. Since `x=1/(1+r)` is strictly decreasing, `x_k^- < x_0(a) < x_k^+`. Therefore `(a,1-x_0(a))` lies in the full eight-coordinate box `B_k`.
5. The positive Taylor floor and positive `Q_T` lower endpoint apply at that minimizer. The global tangent chain then gives welfare strictly above `819612/1000000` at the fixed-hazard global minimum.
6. Every other `x in (0,1)` has welfare at least that minimum, hence also strictly above target. No hazard-coordinate stationarity is needed.

I independently reconstructed the geometry from the JSON using only `Fraction` arithmetic, without importing the project's geometry routines. The checks passed for `Delta=p-c`, every ray/center/radius/bound, every scale/radius identity, all open-cube bounds, and the closed `[0,1]` chain. Every recorded containment slack is exactly zero, as expected from `R_{k,i}=eta+h|Delta_i|`; this is not missing slack. The smallest open-cube coordinate margin over all boxes was `925481/20000000 = 0.04627405`.

The endpoint source seam also matches: [DIAG_BRIDGE.md:42](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/DIAG_BRIDGE.md:42) gives the same `(a,x)` probe divided by `10^8`, and `ray_data()` converts its last coordinate to `s=1-x=8306719/10^8`.

## 5. Shared dependencies and welfare seams

### 5.1 Constructor and verifier share all local proof modules

The import lists are identical for the following modules:

| module | shared names |
|---|---|
| `slack_check` | `Profile`, `rounded_center` |
| `diag_tangent_cut2` | `KSTAR`, `build_model`, `center_e_map`, `interval_eval`, `tangent_eval` |
| `diag_taylor_dag` | `N`, `ZERO`, `evaluate_dag`, `quadratic_floor`, `unit` |
| `diag_taylor_cover` | `gamma`, `order2_tests`, `ray_data` |
| `diag_radial_bracket` | `box_flow_mean`, `interval_sign`, `point_flow` |

See [radial_tube_main.py:29](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_main.py:29) and [radial_tube_verify.py:25](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_verify.py:25). Consequently, the replay detects a stale or inconsistent JSON artifact, but a common-mode error in these routines could reproduce and accept the same error.

### 5.2 Objective identification checked at all ten centers

I ran a separate exact seam check using the explicit 65-node `tree_stats` construction in [slack_check.py:197](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/slack_check.py:197), `check_tree_identities`, `point_flow`, and `tangent_eval`. At every box center it verified:

```text
radial K = retained/lost
welfare = retained/(retained+lost) = K/(1+K)
1-S_raw = retained - K_star*lost
tangent residual <= 1-S_raw
```

All ten centers passed, with 65 nodes each. This supports the identification of the radial objective, explicit tree objective, and tangent residual. It is still a finite-point check, not a proof of the global polynomial identity.

## 6. Objections

### O1 — Material: “independent replay” overstates implementation independence

The verifier reloads JSON in a fresh process, but it recomputes with the same local functions that constructed the artifact. The table entry calling [radial_tube_verify.log](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_verify.log) a “successful independent replay record” should therefore be read as **independent saved-artifact consistency replay**, not independent implementation or independent mathematical verification. Closing this objection requires separately implemented Taylor/interval routines or formally verified shared dependencies.

### O2 — Material but acknowledged: global analytic seams remain dependencies

The verifier checks `N(center)=Q(center)*residual(center)` at ten centers. Ten point identities do not prove the global identity `N_T=Q_T(1-F+cut2_tan)` throughout every box. Nor do finite sign checks reprove TRUE-RADIAL's unique global minimizer or the fixed 65-node topology and tightening bounds on the whole open cube. The welfare conclusion therefore depends on:

- DIAG_TANGENT_CUT2 section 2's global polynomial clearing and tangent inequality;
- TRUE-RADIAL section 4's unique-minimizer and sign theorem;
- the canonical-tree theorem used by `diag_radial_bracket`;
- the analytic soundness arguments for the Taylor remainder and orthant debit method.

I inspected these seams and found no inconsistency, and the note acknowledges them in section 5.8. Nevertheless, “FINITE EXACT CERTIFICATE” must be read as conditional on those analytic results, not as a standalone from-first-principles proof.

### O3 — Minor: the verifier does not fully authenticate the note's schema or fallback history

At [radial_tube_verify.py:89](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_verify.py:89), `eta`, `half`, and `xi` are checked only for positivity and then taken from the artifact; the two search constants are also artifact-derived. At lines 164-175, the verifier recomputes every **recorded** attempt but does not require the exact sequence `[2,3]` on box 0, `[2]` elsewhere, or that earlier attempts be the complete constructor history. Expected hashes are printed, not asserted.

The current artifact itself passes my separate exact checks for all these values and sequences, and its hashes match the note, so this is not a present certificate failure. It is a hardening gap if the script is intended to authenticate the note rather than merely check a self-consistent artifact.

### O4 — Replay limitation: constructor history was not reproduced

[radial_tube_main.py:258](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/radial_tube_main.py:258) overwrites `radial_tube_results.json`, and the note's `tee` commands overwrite logs. I did not run them under the one-file write restriction. Therefore I did not independently reproduce the historical statement that two constructor runs retained the same canonical proof hash. The current artifact, current scripts, and fresh verifier replay are consistent.

## 7. Precise non-destructive replay and audited hashes

Run only the verifier and identity checks:

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab
python3 -B radial_tube_verify.py
python3 -B diag_radial_bracket.py identities
shasum -a 256 RADIAL_TUBE.md radial_tube_main.py radial_tube_verify.py radial_tube_results.json radial_tube_run.log radial_tube_verify.log
```

The identity command prints `IDENTITY SUMMARY PASS ...` and exits 0. On this Mac it also prints `MEMORY LIMIT unavailable current limit exceeds maximum limit`; that warning did not affect the identity checks.

Expected SHA-256 values for the exact files audited here:

| file | SHA-256 |
|---|---|
| `RADIAL_TUBE.md` | `51eb2c0046c5233ed1dbcfd2e8c9d75f9a44884af364adb241b9de83eb16f781` |
| `radial_tube_main.py` | `6375b2a8ba9b970b3e535157bec661ca8167fc5427f61cec6e4dad391ab66b0f` |
| `radial_tube_verify.py` | `0576939ceb4075b1056bf0345ca2a1052e4c7d2c05d0c7d6ee3ce1ab0b9d94d3` |
| `radial_tube_results.json` | `b8a56a6a77de32ca7699b4b85b595451152b8c50239c9ba54d295165517e8ea5` |
| `radial_tube_run.log` | `9d060cf3ca01edd395786ff3fb5a152f26030f2521e600ccf1277ed42a2b8166` |
| `radial_tube_verify.log` | `c1a14ea40688dff4d36ea12cbb883a1c7fbbdda1c970926015cf68fd009b0780` |

Do not run `radial_tube_main.py` during a non-destructive audit: it replaces the saved artifact. A constructor replay should be done only in a disposable copy and followed by the same verifier and hash comparison.

## Conclusion

The order-three fallback, radial endpoint orientation and strict signs, closed-interval containment, and all-scale quantifier argument are internally consistent and replay successfully. I found no basis to reject the claimed diagonal-segment tube certificate. The qualifications are independence and dependency scope: the current verifier is a shared-code consistency replay, and the global welfare/radial theorems remain cited analytic inputs. The proof remains limited to the stated diagonal segment and seven-hazard tube; it is not a global eight-cost, off-diagonal, boundary, or unrestricted-scale-domain theorem beyond the fixed-hazard all-scale argument proved here.
