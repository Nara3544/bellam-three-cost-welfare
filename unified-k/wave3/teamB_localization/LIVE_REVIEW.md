# LIVE_BLOCK.md independent audit

Target: [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md)  
Target SHA-256: `0458a38f47acefb35281183baa68ce010a58ffc17074e588659bbf14b60e9c23`

Checked against: [finite-support/THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) (B)–(F), [TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md), [INACTIVE_TRANSFER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md), [EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md), [FIRST_IDENTITY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FIRST_IDENTITY.md)

## Verdict

**Conditionally sound, with four objections.** The two moment bounds (1) and (2) and their derivations check out algebraically. The auxiliary inequalities are correct. The inactive block identification (l = l') is plausible but under-justified in the writeup. The radial identity application has a scope gap. No counterexample, sign error, or reversed inequality was found.

## 1. Setup and notation

The definitions F = F_l, Q = q/F, C = 1/F, μ = Σ_{i≤l} fᵢcᵢ/F, z = Σ_{i>l} fᵢ(1−cᵢ)/F, d = M/F are consistent. The identity d = C − 1 − z + μ verifies:

- M/F = Σ_{i≤l} fᵢcᵢ/F + Σ_{i>l} fᵢcᵢ/F = μ + Σ_{i>l} fᵢcᵢ/F
- Σ_{i>l} fᵢcᵢ/F = Σ_{i>l} fᵢ/F − Σ_{i>l} fᵢ(1−cᵢ)/F = (1−F)/F − z = (C−1) − z
- Therefore d = μ + (C−1) − z = C − 1 − z + μ. ✓

The F-normalization vs TERMINAL_GLOBAL's q-normalization: L_v^F = Q·L_v^q, g_vi^F = Q·g_vi^q, d^F = Q·d^q. The frozen equation L_v n_v = K L_v − d + Σ g_vi n_child is invariant under this scaling (Q cancels), so the scores n_v and tree weights w are identical in both normalizations. H from TERMINAL_GLOBAL is therefore the correct H here. ✓

## 2. Inactive block identification (l = l')

**Claim.** When l > 0, h = M/(qK) < c₁ by INACTIVE_TRANSFER, and consequently the inactive ranks form exactly the first high record block, giving l = l' where l' is the smallest maximizing cost index at reserve c₁.

**Check.**

- l > 0 implies n(θ₁(1)) = 0: cutoffs θᵢ(1) are nondecreasing in rank (TERMINAL_GLOBAL: "missing a rank implies missing every higher rank"), and n is nondecreasing with n(0) = 0. So n(θ_l(1)) = 0 forces n(θ₁(1)) = 0. INACTIVE_TRANSFER applies and gives h < c₁. ✓
- At reserve R < c₁, the feasible cost bids are {c₁, …, c_m} (same as at reserve c₁) plus the bid at R itself (acceptance q = F₀). Profits (1−cᵢ)Fᵢ of cost bids do not depend on R. So the only new competitor below c₁ is the zero-cost-group bid. "Below c₁ only the zero-cost group can displace this bid" is correct. ✓
- Since c_l = c_{l'} was optimal among all cost bids at reserve c₁, it remains optimal at reserve c_l (only options are removed, profits unchanged). So Y_i ≤ Y_l for all i > l, and "every live high bid profit divided by F is at most 1−c_l" follows: (1−cᵢ)Fᵢ/F_l ≤ (1−c_l)F_l/F_l = 1−c_l. ✓
- All first l' cutoffs coincide: for R just below c₁, the optimal bid is either c_{l'} or R. The switch happens at a single reserve R* where (1−R*)q = (1−c_{l'})F_{l'}. All ranks 1…l' switch from covered to missed at R*. ✓
- l = l': rank 1 is inactive, so n(R*) = n(θ₁(1)) = 0, making all ranks ≤ l' inactive. For i > l', θᵢ(1) ≥ c₁ > h, and since n(v) > 0 for v > h (the zero threshold of the envelope, implied by INACTIVE_TRANSFER's "every positive selected value exceeds h"), ranks > l' are active. ✓

**Objection 1 (documentation gap).** The step "n(v) = 0 for v ≤ h and n(v) > 0 for v > h" is load-bearing for l = l' but is never stated in LIVE_BLOCK.md. It is implied by INACTIVE_TRANSFER's minimum-value argument but should be cited explicitly. The phrase "Consequently the inactive ranks form exactly the first high record block" compresses several nontrivial steps (zero-threshold property, reserve-independence of cost-bid profits, single switching point R*) into one sentence.

## 3. Auxiliary inequalities

With a = Σ_{i>l} fᵢ/Fᵢ:

| Inequality | Verdict | Reason |
|---|---|---|
| C ≥ exp(a) | ✓ | C = 1/F_l = Π_{i>l} (1 − fᵢ/Fᵢ)⁻¹ ≥ exp(Σ fᵢ/Fᵢ) = exp(a) |
| z ≤ (1−c_l)a | ✓ | Y_i ≤ Y_l for i > l gives (1−cᵢ) ≤ (1−c_l)F_l/Fᵢ; summing fᵢ(1−cᵢ)/F_l ≤ (1−c_l)Σ fᵢ/Fᵢ |
| C ≤ (K+1)z | ✓ | High equality 1 = Σ_{i>l} fᵢ(1−cᵢ)n_K(θᵢ(1)) ≤ (K+1)Σ_{i>l} fᵢ(1−cᵢ) = (K+1)F_l·z |
| (1−Q)h ≤ μ | ✓ | μ ≥ c₁(F_l−q)/F_l = c₁(1−Q) (all inactive costs ≥ c₁ except c₀=0), and h < c₁ |
| μ ≤ (1−Q)c_l | ✓ | μ = Σ_{1≤i≤l} fᵢcᵢ/F_l ≤ c_l Σ_{1≤i≤l} fᵢ/F_l = c_l(1−Q) |
| d < KQ c₁ | ✓ | Equivalent to M/(qK) < c₁, i.e. h < c₁. Valid for l > 0 only, as stated |
| 1−c_l ≥ exp(1)/(K+1) | ✓ | exp(a) ≥ e·a (min of exp(a)/a at a=1), chained with C ≥ exp(a), C ≤ (K+1)z, z ≤ (1−c_l)a; a > 0 since otherwise C ≤ (K+1)z = 0 contradicts C > 0 |

The l = 0 cases of the first three: C ≥ exp(a) and C ≤ (K+1)z hold as above. z ≤ (1−c₀)a = a uses Yᵢ < 1 (from θ₁(1) > 0), giving (1−cᵢ)Fᵢ < q, hence fᵢ(1−cᵢ)/q < fᵢ/Fᵢ pointwise. ✓

## 4. Moment bound (1): C + dH ≤ K D z/(Q U)

**Derivation check.**

- Σ_{nonroot} w v ≤ z/Q: INACTIVE_TRANSFER's edge cancellation ("Multiplying by w and cancelling retained edges gives Σ_nonroot w v ≤ Z_live") with Z_live = Σ_{i>l} fᵢ(1−cᵢ)/q = z/Q. The F-normalized version L_v = Qv + Σ g_vi gives the same bound after cancelling retained edges. ✓
- L_v ≤ Dv/U: E is convex with E(0) = 0, so E(v)/v ≤ E(U)/U for v ∈ (0, U], giving L_v = E(v)/F ≤ (v/U)·E(U)/F = Dv/U. ✓
- C = K Σ w L_v − dH: summing the frozen equations L_v n_v = K L_v − d + Σ g_vi n_child with weights w over all selected nodes. The edge-flow cancellation w_v·g_vu = w_u·L_u reduces the double sum to Σ_{nonroot} w L n, which cancels the left side except the root term. The root contribution Σ_{first-level} w_u L_u n_u = Σᵢ fᵢ(1−cᵢ)/F · n_K(θᵢ(1)) = C by the high equality (THEOREM.md (B)–(F), EXPOSURE.md). ✓
- Chain: C + dH = K Σ w L_v ≤ K(D/U) Σ w v ≤ K(D/U)(z/Q) = K D z/(Q U). ✓

**No objection.** The derivation is correct.

## 5. Moment bound (2): C ≤ K D H − d Q U H²/z

**Derivation check.**

- Divide each frozen equation by L_v: n_v = K − d/L_v + Σ (g_vi/L_v) n_child. Sum with weights w over nonroots.
- Child coefficient: w_v·g_vi/L_v = w_child·L_child/L_parent ≤ w_child since values decrease along edges and L is increasing. ✓
- The difference Σ_{nonroot} w n_v − Σ_{children of nonroots} w n_child = Σ_{first-level} w n. So Σ_{first-level} w n ≤ KH − d Σ w/L_v. ✓
- First-level sum ≥ C/D: for first-level child u of rank i, w_u n_u = fᵢ(1−cᵢ)/E(θᵢ(1)) · n_K(θᵢ(1)) ≥ fᵢ(1−cᵢ)/(D·F) · n_K(θᵢ(1)) (since E(θᵢ(1)) ≤ E(U) = D·F). Summing and using the high equality gives ≥ C/D. ✓
- Cauchy-Schwarz: (Σ w/L_v)(Σ w L_v) ≥ H², so Σ w/L_v ≥ H²/(Σ w L_v). From (1), Σ w L_v = (C+dH)/K ≤ D z/(Q U). Hence Σ w/L_v ≥ Q U H²/(D z). ✓
- Substituting: C/D ≤ KH − d·Q U H²/(D z), multiply by D: C ≤ K D H − d Q U H²/z. ✓

**No objection.** The derivation is correct.

## 6. Secondary bound H ≥ C/(KD − d)

From C/D ≤ KH − KdH²/(C+dH) (same Cauchy argument with the exact Σ w L_v = (C+dH)/K), multiplying by D(C+dH)/C and simplifying yields C + dH ≤ KDH, hence H ≥ C/(KD−d). ✓

**Objection 2 (unproved condition).** The condition KD > d is stated ("with KD>d") but never derived from the setup. KD > d is equivalent to K·E(U) > M. While plausible at an attaining seller (since U > h = M/(qK) and E(U) ≥ qU gives K·E(U) ≥ KqU > qM/(q) = M·q… this chain actually gives K·E(U) > qM, not M), the text does not provide the proof. This should either be derived or listed as a hypothesis.

## 7. Radial use

**Claim.** "For the radial identity (2) in INACTIVE_TRANSFER the first-level scores alone contribute at least C/D. Thus (K+1−C/Q)H ≥ C/Q+C/D."

**Check.** INACTIVE_TRANSFER equation (2) is Σ_{nonroot} w(K+1−n_v) = (1+H)/q. Rewriting: Σ_{nonroot} w n_v = (K+1)H − (1+H)/q. Since deeper nonroot scores are nonnegative, Σ_{nonroot} w n_v ≥ Σ_{first-level} w n_v ≥ C/D. Therefore (K+1)H − (1+H)/q ≥ C/D, which rearranges to (K+1 − 1/q)H ≥ C/D + 1/q. With 1/q = C/Q (since C/Q = (1/F)/(q/F) = 1/q), this is (K+1−C/Q)H ≥ C/Q + C/D. ✓

**Objection 3 (scope gap).** INACTIVE_TRANSFER's equation (2) is derived under the explicit assumption n(θ₁(1)) = 0 (its opening line: "In TERMINAL_GLOBAL's attaining setting suppose n(θ₁(1))=0"). This corresponds to l > 0 in LIVE_BLOCK.md. But LIVE_BLOCK.md opens with "No activation or ordering hypothesis is imposed" and never restricts the final radial inequality to l > 0. For l = 0 (full activation), INACTIVE_TRANSFER's (2) is not available, and the radial conclusion (K+1−C/Q)H ≥ C/Q+C/D is unjustified in that case. The text should either limit the radial conclusion to l > 0 or provide a separate derivation for l = 0.

**Objection 4 (normalization mixing).** The radial identity (2) is stated in q-normalization ((1+H)/q on the right). LIVE_BLOCK.md works in F-normalization throughout. The weights w and scores n_v are normalization-invariant (Section 1 above), so the identity carries over unchanged — but the text does not note this. A reader could mistakenly think the right side should be (1+H)/F. The conversion 1/q = C/Q is used silently.

## 8. Arbitrary choice of maximizers

The final claim "These estimates remain valid for an arbitrary choice of maximizers" is correct. Every bound used — Σ w v ≤ z/Q (edge cancellation), L_v ≤ Dv/U (convexity), C = K Σ w L_v − dH (frozen equations + high equality), Σ_{first-level} w n ≥ C/D (high equality, which EXPOSURE.md confirms holds "for every such choice, including ties"), and Cauchy-Schwarz — holds for any frozen maximizing tree. ✓

## Summary of objections

1. **Inactive block identification under-justified.** The zero-threshold property of the envelope (n(v) = 0 iff v ≤ h) is load-bearing for l = l' but never cited. The compression "Consequently the inactive ranks form exactly the first high record block" skips the reserve-independence of cost-bid profits and the single-switching-point argument.
2. **KD > d unproved.** The bound H ≥ C/(KD−d) requires KD > d, which is asserted but not derived.
3. **Radial identity scope gap.** INACTIVE_TRANSFER's equation (2) requires n(θ₁(1)) = 0 (l > 0), but the radial conclusion is presented under "No activation or ordering hypothesis is imposed" without restricting to l > 0.
4. **Normalization mixing undocumented.** The radial identity is imported in q-normalization while the document works in F-normalization; the invariance of w and n_v across normalizations is not noted.

## Reservations

- External dependencies (finite-support/THEOREM.md (B)–(F), TERMINAL_GLOBAL.md's frozen certificate framework, INACTIVE_TRANSFER.md's h < c₁ and edge cancellation, EXPOSURE.md's high equality and value bound) were checked for consistency but not re-proved.
- The unfolding/cancellation framework (w_v·g_vu = w_u·L_u, flow cancellation in sums) was verified algebraically but not re-derived from the canonical recursion of THEOREM.md (C).
- No numerical verification script accompanies LIVE_BLOCK.md (unlike TERMINAL_GLOBAL.md with verify_terminal.py). The inequalities are purely analytic; a rational-subdivision checker similar to verify_terminal.py would strengthen confidence in any downstream numerical use.
- This review covers SHA-256 `0458a38f…e9c23`. Any subsequent edit requires re-review.
