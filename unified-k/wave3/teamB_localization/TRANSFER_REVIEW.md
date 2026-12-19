# Independent review of INACTIVE_TRANSFER.md

Target: [INACTIVE_TRANSFER.md](INACTIVE_TRANSFER.md)  
Target SHA-256: `3f14b97c143e4497da199ab81598bf99b27430dd6ff3c2e6a105c3bbf8a48407`  
Checked against: [TERMINAL_GLOBAL.md](TERMINAL_GLOBAL.md) (`7272bbbabb7c02aa9791fbf808003fb9ed752b3cfae9cb896faa451b20552956`), [finite-support/THEOREM.md](../../../finite-support/THEOREM.md) (`3e1138357c078cd51f25f57532e96740597ac11cc5304467c296d5b4ce211c9b`), [EXPOSURE.md](EXPOSURE.md), [continuous/ADJACENT.md](../../../continuous/ADJACENT.md) §§1–2, [continuous/SUPPORT.md](../../../continuous/SUPPORT.md) §3, [TERMINAL_REVIEW.md](TERMINAL_REVIEW.md).

Method: every algebraic step was re-derived independently from THEOREM (B)–(F) and TERMINAL_GLOBAL's unfolding convention, then verified numerically on real frozen trees built from random sellers (exact-rational cutoffs, grid envelope, K = 91/20). The calculus identities (unfolding vs. finite differences of the frozen bound) are exact given the tree, so grid error affects only tree structure, not the identity checks. All scripts lived in `/tmp/transfer_review` (outside the repo); no git operations; this file is the only repo write.

---

## Verdict

**The main result — inequality (1) `h < c` and `h(1+H)/q ≤ (K−d/c)·Z_live`, via equation (2) — is algebraically correct.** Every step was re-derived and verified numerically on real frozen trees: both variations' local sources, the root sources, the leaf-motion term, the weight/flow identity giving `Σ wv ≤ Z_live`, the per-node bounds, and the final assembly. One exposition gap (the stationarity step behind (2) is not stated) and one unsupported claim (`c>(1+p)h`) remain.

**The "stronger test" at the end contains a genuine algebraic error.** The debit formula `(1−c/v)(K−d/T−pdv/T²)` is inconsistent with the document's own (correct) leaf-motion term `p(v−c)d(v−T)/T²` and with its own (correct) `T'=(v−T)/q`. Taken literally, the resulting per-node bound is **false on real frozen trees** (reproducible exact-rational counterexample below). The correctly derived replacement is `D* = max_{c≤v≤1}(1−c/v)[K−d/c−pd(v−c)/c²]₊`, which is strictly stronger than (1) but strictly weaker than the document's formula. With positive-part flooring, the document's final formula was not violated in any sampled tree, but its derivation as written is invalid and the floored per-node claim requires an extra inequality the text never states.

---

## 1. Verified: setup, cutoffs, and `h < c`

Notation matches EXPOSURE/TERMINAL_GLOBAL (costs `0=c₀<…<c_m`, `q=f₀`, `p=f₁/q`, `d=M/q`, `h=d/K`, `n=N/λ`, `K+1=1/λ`). The node identity `(K−n_v)E+Σgᵢn_child = M` (unnormalized) follows from THEOREM (C) with `W=M+E` and `K=1/λ−1`; at selected nodes `n_v=ψ_K(v)` because `n(v)≤n(x)=ψ(v)` for `v≤x` by monotonicity.

- Cutoff formula `T = v−max_{i≥1}Fᵢ(v−cᵢ)/q` for retained rank-one edges (`v>c₁`): verified against an independent brute-force reserve sweep, **294/294** exact-rational checks; `T<c₁` for `v>c₁`: **177/177**; `T'=(v−T)/q` under the q-variation: **175/175** exact-rational checks.
- `h<c`: the least value of the finite canonical worst buyer is `≤c₁`, else `c₁` lies strictly below the least buyer value and the SUPPORT §3 collapse (move all costs below the least value to zero) gives `≤k−1` costs at the same guarantee, contradicting ADJACENT's strict `γ_{k−1}>γ_k`. Selected values carry positive score, so the minimum selected value `v_min≤c₁` satisfies `n(v_min)=(K−d/v_min)⁺>0`, hence `h<v_min≤c` (equality `v_min=c` included). Verified on trees: every positive selected value exceeds `h` (**144/144**); nodes with `v≤c` have `n_v=K−d/v` and no children (**59/59**). Framework-dependent (SUPPORT §3 is stated in the continuous setting; EXPOSURE asserts the comparison needs only attainment plus a lower buyer bound) — same class of dependency as EXPOSURE.md itself.

## 2. Verified: first (scaling) variation and equation (2)

Under `v↦1−(1+ε)(1−v)` for positive costs and selected nonroot values (root value 1 fixed): `E'=E−q`, `M'=M−1+q`, positive-cost gains scale by `(1+ε)` — all re-derived. Feasibility of retained edges is preserved exactly: at reserve `R'=φ(R)` all feasible bids' profits scale by `(1+ε)` (acceptances preserved because `φ` maps costs to costs and is increasing), so miss status at the argument-as-reserve is preserved, for either sign. The unnormalized local source is `1−q−q(K−n_v)` and the root source is `B(0)` (=1 at the attaining seller). **Numerical check: finite-difference `dB/dε` equals `B(0)+Σ_nonroot w_v[1−q−q(K−n_v)]` on 28/28 random trees.**

**Gap (exposition):** the text jumps from "The root source is 1" to "Hence (2)" without stating the stationarity step. (2) `Σ_nonroot w(K+1−n_v)=(1+H)/q` is equivalent to `dB/dε=0` for this two-sided variation, which requires (i) two-sided feasibility (asserted), (ii) `B(ε)≤1` at nearby sellers (TERMINAL_GLOBAL framework, canonical test at `λ=1−γ_k`), and (iii) `B(0)=1` (frozen bound tight at the attaining seller — asserted in TERMINAL_GLOBAL for the full-activation setting; it should be re-asserted here). The algebra itself is verified: `dB/dε = B(0)+(1−q)H−q·Σw(K−n_v)` on **28/28** trees, and (2) follows from `dB/dε=0`, `B(0)=1` by `Σw(K+1−n_v) = [1+(1−q)H]/q + H = (1+H)/q`.

## 3. Verified: q-variation sources, root source, leaf motion

Under `q↑` at unit speed at the expense of `f₁` (values fixed, costs fixed): `M'=−c`, `E'=min(c,v)`, `g₁'=−(v−c)₊`, so the remaining local source is exactly
`R_v = c+(K−n_v)min(c,v)−(v−c)₊n₁(v)` — re-derived and **verified against finite differences of the frozen bound on 28/28 random trees** (full unfolding: root source + `Σw_vR_v` + motion terms).
- Root source `= −(1−c)·V₁ = 0` exactly because the root rank-one edge is dead (`n(θ₁(1))=0`); this is precisely where the inactive-first hypothesis enters. Verified: trees with a live root rank-one edge have nonzero root source and the unfolding still matches when that term is included.
- Old misses persist (bids below `c` gain profit, higher bids unchanged), so fixed arguments remain feasible; the variation is one-sided, hence "derivative must be nonpositive" is the correct one-sided conclusion.
- Rank-one leaves sit exactly at their cutoffs (ψ strictly increasing on `(0,c₁]`), have no children, and moving a leaf to its new cutoff adds, per unit parent weight, exactly `M_p = p(v−c)d(v−T)/T² ≥ 0` — re-derived three ways and **verified numerically** (the 28/28 check includes moving leaves; per-node decomposition matched `s_leaf = R_leaf + qdT'/T` to 8 decimals).

## 4. Verified: weights, flow identity, `Σwv ≤ Z_live`, per-node bounds, assembly of (1)

- Weights `w_child = w_parent·g_edge/E(child)` and the flow identity `Σ_edges w_p·g = Σ_nonroot w_uE(u)` re-derived from THEOREM (F); combined with `E(v)=qv+Σgᵢ` this gives `q·Σ_nonroot w_vv = q·Z_live − Σ_v w_v·Σ_{discarded i}gᵢ(v) ≤ q·Z_live`, i.e. `Σwv ≤ Z_live` with discarded gains only reducing the left side — **28/28** on random trees.
- Per-node main bound `R_v ≥ h(K+1−n_v)−(K−d/c)v`: re-derived in both cases (`v≤c`: `R_v=c+d`, residual `(c−h)+d(1−h/v)+(K−d/c)v>0`; `v≥c`: uses `n₁(v)≤K−d/c` and `K+1−n_v≥0`) — **27/27** on `h<c` trees; `n₁(v)≤K−d/c` **49/49**.
- Assembly: `0 ≥ dB/dε = 0 + ΣwR_v + ΣwM_p ≥ h·Σw(K+1−n_v) − (K−d/c)Σwv = h(1+H)/q − (K−d/c)Σwv ≥ h(1+H)/q − (K−d/c)Z_live`, using (2) and `K−d/c>0`. All steps verified; the aggregated main-debit inequality held **14/14** on `h<c` trees.

## 5. Error: the stronger-test debit is inconsistent with the stated motion term

The document states the leaf motion adds `p(v−c)d(v−T)/T²` per unit parent weight (correct — §3 above, verified numerically) and `T'=(v−T)/q` (correct — 175/175). But the stronger test then uses the per-node debit `(1−c/v)(K−d/T−pdv/T²)`. These do not match. With the stated motion term, the exact per-node identity is

`R_v + M_p − h(K+1−n_v) + v·(1−c/v)(K−d/T−pd(v−T)/T²) = (c−h)(1+K−n_v) ≥ 0`,

i.e. the derivable debit is `(1−c/v)(K−d/T−pd(v−T)/T²)` — with `pd(v−T)/T²`, not `pdv/T²`. The document's formula is exactly what one gets from the motion `p(v−c)dv/T²`, i.e. from `T'=v/q`, contradicting its own `T'=(v−T)/q`. Verified: the residual with the corrected debit equals `(c−h)(1+K−n_v)` exactly (**10/10** algebra checks; **0 failures in 58 rank-one edges** across two batches), while the document's literal per-node bound `R_v+M_p ≥ h(K+1−n_v) − v·(1−c/v)(K−d/T−pdv/T²)` **fails on real frozen trees** (9 failures in one 100-seller batch).

Reproducible counterexample (exact rationals, K=91/20): seller costs `[0, 129/500, 299/1000, 397/1000, 487/1000, 643/1000]`, masses `[55,28,19,3,2,32]/139` (so `q=55/139`, `c=0.258`, `p=28/55`, `d≈0.648109`, `h≈0.142442`). Frozen tree node `v=0.478072` (weight 0.316441, `n_v=3.797395`) with retained rank-one leaf `T=0.14596335`: `R_v=0.42801220`, `M_p=1.13188113`, `h(K+1−n_v)=0.24964380`. The document's debit gives residual `−0.29493887 < 0` (bound violated); the corrected debit gives residual `+0.20252832 = (c−h)(1+K−n_v)` exactly.

Nuance, for fairness: all observed literal-claim failures occur when the document's debit is *negative* (where the literal claim overstates the bound). With positive-part flooring per node, no failure was observed in 48 sampled edges, and the aggregated final formula held 14/14 on sampled trees. But the floored per-node claim is also not derived in the text: by the identity above it requires `(c−h)(1+K−n_v) ≥ p(v−c)d/T` whenever the document's debit is positive, which is neither stated nor proven. Random-tree samples cannot settle the attaining case (there `ΣR+ΣM ≤ 0` by stationarity, making the chain tighter, not looser).

**Corrected stronger test (derived and verified):** replace `K−d/c` in (1) by
`D* = max_{c≤v≤1} (1−c/v)[K−d/c − p·d·(v−c)/c²]₊`.
The corrected debit is increasing in `T≤c` (derivative `(1−c/v)[d/T²+pd(2v−T)/T³]>0`), so the max at `T=c` is valid; `D* < K−d/c` strictly (**19/19** inactive-first trees), so this is still strictly stronger than (1). The document's `D*_doc = max(1−c/v)[K−d/c−pdv/c²]₊` is smaller (stronger) and is **not** derivable from the stated motion term; the text should either adopt `D*` above or supply a valid derivation of `D*_doc` (which must prove the extra inequality `(c−h)(1+K−n_v) ≥ p(v−c)d/T`).

## 6. Underived claim: `c > (1+p)h`

"In particular `c>(1+p)h` is necessary" is asserted with no derivation, and I could not derive it from (1) or from the corrected stronger test. Note `c>(1+p)h ⟺ cP₁>h ⟺ n(c₁)>K·a₁` (first hazard `a₁=f₁/F₁`). It fails on generic sellers (e.g. costs `[0,0.2]`, masses `[0.1,0.9]`: `h≈0.396 > c=0.2`), so it must use the attaining setting; from (1) with `Z_live ≤ Z−p(1−c)` and `H≥0` one only gets `h ≤ K·W₂·c/(c+K·W₂)` with `W₂=Σ_{i≥2}fᵢ(1−cᵢ)`, which implies `c>(1+p)h` only under the extra unproven condition `K·W₂·p ≤ c`. The derivation should be supplied or the claim removed.

## 7. Stronger inequalities available (all verified on samples)

1. **`Z_live ≤ Z − p(1−c)`**: rank 1 is dead (`n(θ₁(1))=0`), so `Z_live = Σ_{i≥2, live} zᵢ ≤ Σ_{i≥2} zᵢ = Z − z₁ = Z − p(1−c)` (**19/19** inactive-first trees). This strengthens any use of `Z_live`, e.g. (1) becomes `h(1+H)/q ≤ (K−d/c)(Z−p(1−c))`.
2. **Zero-debit refinement**: nodes without a retained rank-one edge satisfy `R_v ≥ h(K+1−n_v)` exactly (debit zero, not `(K−d/c)v`) — **95/95**. So the debit in (1) applies only at rank-one-edge nodes: `h(1+H)/q ≤ Σ_{r1 nodes} w_v·v·D(v,T_v) ≤ D*·Σ_{r1 nodes}w_vv ≤ D*·Z_live`, strictly stronger than (1) whenever `D*<K−d/c`.
3. **Keep the exact residual** `(c−h)(1+K−n_v) ≥ 0` at rank-one-edge nodes for a node-dependent strengthening instead of the uniform `D*`.
4. From (2) and `n_v≤K+1`: `(1+H)/q ≤ (K+1)H`, so `H ≥ 1/(q(K+1)−1)` when `q(K+1)>1`, strengthening the left side of (1).

## 8. Reservations (framework-level, not re-proven here)

- Stationarity inputs: `B(0)=1` (frozen bound tight at the attaining seller), `B(ε)≤1` at nearby sellers, one-sided `dB/dε≤0` for the q-variation, two-sided `=0` for the scaling variation. Same class as TERMINAL_GLOBAL; unlike TERMINAL_REVIEW, the unfolding identities themselves **were** re-derived and verified numerically here (28/28 both variations).
- `n_v ≤ K+1` uses the canonical test passing (`N(c_m)≤1`) at the attaining seller; `K≤91/20` from the k=8 witness (UNIFORM).
- `h<c` uses SUPPORT §3 + ADJACENT strict decrease (continuous-setting collapse; EXPOSURE asserts applicability with attainment plus a lower buyer bound).
- Frozen-tree construction with arbitrary maximizer selection: same reservation as TERMINAL_REVIEW item 4; rank-one leaves are unambiguous (selected exactly at the cutoff by strict increase on `(0,c₁]`).
- Numerical checks used random sellers, not attaining pairs; they verify the algebra and the per-node bounds on real trees, not the stationarity step, and cannot confirm or refute attaining-only claims such as (1) itself or `c>(1+p)h`.

## Reproduction

Scripts (outside the repo): `/tmp/transfer_review/{core,tree,run_checks,run_stats,run_final,run_floored,run_counter,run_final2}.py`. Key commands: `python3 run_checks.py` (unfolding vs finite differences, 28/28 both variations; `Σwv≤Z_live` 28/28; main bound 27/27; debit residuals), `python3 run_counter.py` (exact-rational counterexample + strengthening checks), `python3 run_floored.py` (positive-part flooring nuance), `python3 run_final2.py` (cutoff formula 294/294, `T'=(v−T)/q` 175/175, `T<c₁` 177/177). Seeds are fixed in the scripts.
