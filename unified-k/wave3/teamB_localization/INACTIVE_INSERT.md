# Insertion comparison at fixed R for the inactive first high branch

Attack on the open branch left by TERMINAL_GLOBAL and FIRST_GLOBAL: an
attaining adverse pair at k≥8 (m=k−1 positive ranks) whose first positive
rank is **inactive at the high value**, n(θ₁(1))=0, while the first rank is
a **weak record**, Y₁ ≥ max_{i≥2} Yᵢ. FIRST_GLOBAL excludes the strict
record under n(θ₁(1))>0 (contrapositive: a strict record forces
inactivity), so this note covers exactly the remaining first-high cases:
the strict record (automatically inactive) and the top tie with an
inactive first rank.

Notation as in EXPOSURE.md / PREFIX_REDUCTION.md §0: costs 0=c₀<…<c_m,
masses fᵢ, Fᵢ cumulative, q=F₀, Pᵢ=q/Fᵢ, hazards aᵢ=fᵢ/Fᵢ,
Yᵢ=(1−cᵢ)/Pᵢ (so (1−cᵢ)Fᵢ=qYᵢ), zᵢ=aᵢYᵢ=fᵢ(1−cᵢ)/q, M=Σfᵢcᵢ, d=M/q.
High value normalized to 1; K=γ_k/(1−γ_k); n=n_K the scaled canonical
envelope, n(u)=(K−d/u)⁺ on (0,c₁], activation threshold ℓ_C=d/K.
Throughout, x:=Y₁, s:=1−x, r:=s/x, u:=a₁, R:=r+u, A:=Σaᵢ,
a:=Σaᵢyᵢ with yᵢ:=Yᵢ/x (y₁=1). For k≥8,
K ∈ [Γ/(1−Γ), K_D^(8)] ⊆ [4.0379, 4.5437]
(Γ=0.8015037351341864 proved for general distributions; k=8 witness upper).

**Outcome.** The branch is **not excluded** here. This note proves the
structural lemmas of the branch (§1–§2), the exact algebra of the
fixed-R smaller-first-hazard family including the exact scaled-mean
recomputation (§4), and the insertion-comparison stationarity statement
with its precise allowedness lemma (§5); it then records four barriers
(§6) — including a proof that the scalar relaxation is feasible and that
the sharpest envelope bound proved here still exceeds 1 at real branch
sellers near the activation boundary — plus numerical evidence that the
branch high test stays bounded away from 1 (§7). All exact-rational
checks referenced below live in scripts outside the repository (see §8);
no repository file other than this note was touched.

## 1. Structural lemmas of the branch (proved)

**Lemma L1 (first cutoff).** Under the weak record, θ₁(1) = max(0, min(c₁, 1−x)) = (1−x)⁺, because c₁ = 1−(1−a₁)x ≥ 1−x.

*Proof.* At value 1 and reserve R<c₁, bids in [R,c₁) have acceptance q and best profit (1−R)q at p=R; bids cⱼ (j≥1) earn (1−cⱼ)Fⱼ=qYⱼ≤qx (weak record); intermediate prices are dominated by the lower cost; opt out earns 0. Rank 1 is missed iff the optimal bid is <c₁, which under adverse ties (equality goes to the smaller acceptance q<F₁) is exactly (1−R)q ≥ qx, i.e. R ≤ 1−x. For R≥c₁ every feasible bid is ≥c₁. Hence I₁(1)=[0,min(c₁,1−x)] up to endpoint conventions and θ₁(1)=max(0,min(c₁,1−x))=(1−x)⁺. ∎

**Lemma L2 (inactivity criterion).** If x<1 then n(θ₁(1))=0 ⟺ K(1−x) ≤ d. If x≥1 the first rank is automatically inactive (θ₁(1)=0).

*Proof.* x<1 gives θ₁(1)=s=1−x∈(0,c₁] by L1. On (0,c₁], E(u)=qu and the recursion sum is empty, so n(u)=(K−d/u)⁺ (PREFIX_REDUCTION §0); n(s)=0 ⟺ K ≤ d/s. ∎

**Lemma L3 (high equality without the first term).** Σ_{i≥2} zᵢ n(θᵢ(1)) = 1/q.

*Proof.* The high equality Σ_{i≥1} fᵢ(1−cᵢ)n(θᵢ(1))=1 (EXPOSURE.md, from ADJACENT §2) divided by q, minus the vanishing first term z₁n(θ₁(1))=0. ∎

**General cutoff formula (reserve sweep).** For any seller, value v and rank i,
Rgt := max(0, max_{j≥i}(v−cⱼ)Fⱼ), and for l≤i−1 with (v−c_l)F_l ≥ Rgt put R_l* := v−Rgt/F_l; then
θᵢ(v) = max(0, min(v, cᵢ, max_l R_l*)).
*Proof.* At reserve R<cᵢ the bids below cᵢ are p=max(R,c_l), l≤i−1, with profits (v−max(R,c_l))F_l, plus opt out; the bids ≥cᵢ earn at most Rgt (independent of R). Adverse ties give the smaller acceptance to the left side, so rank i is missed iff max(0,max_{l≤i−1}(v−max(R,c_l))F_l) ≥ Rgt. Each term is nonincreasing in R and crosses Rgt at R_l*, giving the formula. ∎

**Lemma L4 (cutoffs under the weak record).** For i≥2, with Y₊ⁱ:=max_{j≥i}Yⱼ and l*(i):=max{l∈[1,i−1]: Y_l ≥ Y₊ⁱ} (nonempty by the weak record),
θᵢ(1) = max(0, min(cᵢ, 1−P_{l*(i)}Y₊ⁱ)).

*Proof.* At v=1, Rgt=qY₊ⁱ. Rank l=1 qualifies since (1−c₁)F₁=qx ≥ qY₊ⁱ. For qualifying l≥1, R_l*=1−qY₊ⁱ/F_l=1−P_lY₊ⁱ, increasing in l; l=0 gives R₀*=1−Y₊ⁱ ≤ 1−P_{l*}Y₊ⁱ. So the max is 1−P_{l*}Y₊ⁱ at the largest qualifying l. ∎

**Lemma L5 (first-price domination).** Under the weak record, (v−c₁)F₁ ≥ (v−cⱼ)Fⱼ for all v≤1 and j≥2. Consequently, for i≥2 and v∈[c₁,1], θᵢ(v) ≥ c₁ and θᵢ(v) is determined by the l≥1 terms of the cutoff formula alone.

*Proof.* g(v):=(v−c₁)F₁−(v−cⱼ)Fⱼ has g(1)=q(Y₁−Yⱼ)≥0 and g′(v)=F₁−Fⱼ<0, so g(v)≥0 for v≤1. Then Rgt(v) ≤ (v−c₁)F₁ for v∈[c₁,1], so l=1 qualifies and R₁*(v)=v−Rgt/F₁ ≥ c₁; also R_l*>R₀* for l≥1 since F_l>q. ∎

**Lemma L6 (rank-1 cutoff is linear; low first leaves).** Under the weak record, for v∈[c₁,1],
θ₁(v) = max(0, (c₁−a₁v)/(1−a₁)),
decreasing linearly from c₁ at v=c₁ to s=1−x at v=1. A rank-1 child at node v carries positive n exactly when v < v* := (c₁−ℓ_C(1−a₁))/a₁ (a₁>0); in particular **no low first leaf with positive n exists anywhere iff c₁ ≤ ℓ_C = d/K**.

*Proof.* For i=1 the cutoff formula has only l=0; by L5, Rgt¹=(v−c₁)F₁ on [c₁,1], so θ₁(v)=max(0,min(v,c₁,v−(v−c₁)F₁/q)) and v−(v−c₁)F₁/q = v−(v−c₁)/P₁ = (c₁−a₁v)/(1−a₁), which lies in [0,c₁]∩(−∞,v] on [c₁,1]. At v=1 it equals (c₁−a₁)/(1−a₁)=1−x=s. Positive n iff θ₁(v)>ℓ_C, i.e. v<v*; and θ₁(v)≤c₁ always, so c₁≤ℓ_C kills all rank-1 children. ∎

## 2. An envelope upper bound (proved)

**Lemma L7 (Lemma I).** For all u∈(0,c_m], n(u) ≤ Φ(u) := max(0, (K·E(u)−M)/(q·u)). Moreover t↦(K·E(t)−M)/(q·t) is nondecreasing.

*Proof.* Monotonicity: within (c_j,c_{j+1}], E′=F_j and the derivative numerator is K(F_jt−E(t))+M = KΣ_{i≤j}fᵢcᵢ+M > 0; E is continuous across intervals. Induction on intervals. On (0,c₁], E=qu and n=(K−d/u)⁺=Φ exactly. For u∈(c_j,c_{j+1}]: n(u)=max(n(c_j), sup_{t∈(c_j,u]}ψ(t)). By induction n(c_j)≤Φ(c_j)≤Φ(u). For t in the interval and i≤j, θᵢ(t)≤cᵢ≤c_j, so the induction hypothesis gives n(θᵢ(t))≤Φ(θᵢ(t))≤Φ(t); hence ψ(t) ≤ K+(Φ(t)(E(t)−qt)−M)/E(t) ≤ Φ(t), the last step being KE(t) ≤ Φ(t)qt+M, i.e. Φ(t) ≥ (KE(t)−M)/(qt), which holds with equality. ∎

**Corollary (per-cutoff high-test bound).** In the branch (b:=θ_m(1)>0),
S := Σ_{i≥1}fᵢ(1−cᵢ)n(θᵢ(1)) = qΣ_{i≥2}zᵢn(θᵢ(1)) ≤ q·min(K+1, Φ(b))·x(a−u),
and the sharper per-cutoff form S ≤ q·Σ_{i≥2}zᵢ·Φ(θᵢ(1)).

**Lemma L8 (scalar necessary system).** Any attaining seller in the branch with x<1 satisfies, with B:=A−u:
(I) 1/q ≤ (K+1)x(a−u); (II) 1/q ≥ 1+xa+K(1−x); (III) x[K(a+1)−(K+1)u] ≥ 1+K; (IV) e^A ≤ (K+1)x(a−u), hence A < 2.72 (e^A ≤ (κ+1)A with κ=91/20 fails at A=2.72; the root of e^A=(κ+1)A is ≈2.713); and S ≤ (K+1)x(a−u)/(1+xa+K(1−x)).

*Proof.* (I): L3 with n≤K+1 (test (D) part 1) and Σ_{i≥2}zᵢ=x(a−u). (II): L2 with 1/q=1+d+xa. (III): (I)+(II). (IV): q=Π(1−aᵢ)≤e^{−A} with (I). The S bound combines (I) and (II). ∎

## 3. Scalar search result (barrier B4, preview)

The system (I)–(IV) plus inactivity is **feasible with margin**: an exact grid scan over K∈{4.04,4.2,4.4,4.544}, x, u, A, a, q (q free in (0,(1−u)e^{−(A−u)}]) finds 336/6624 feasible points, e.g. K=4.544, x=0.99, u=0.01, A=a=1.5, q=0.2231, d=2.00 (margin (K+1)x(a−u)−1/q = 3.70). Note the exp bound on q is not attainable for finitely many hazards, so this is a relaxation statement; but the per-cutoff L7 bound computed on **real** branch sellers also stays above 1 near the activation boundary (§7), so no scalar bound proved here excludes the branch.

## 4. The fixed-R smaller-first-hazard family (insertion comparison)

Define S(u′) for u′∈(0,u): same later hazards aᵢ (i≥2) and same yᵢ, with R=r+u fixed, r′=R−u′, x′=1/(1+r′). This is the FIRST_GLOBAL u-variation read as a comparison against a **smaller first hazard at fixed R**. All identities below are exact and were verified in rational arithmetic on 300 random weak-record sellers (0 mismatches).

**T1 (masses).** q′=q(1−u′)/(1−u); Fᵢ′=Fᵢ for i≥1; fᵢ′=fᵢ for i≥2; the mass Δm:=q(u−u′)/(1−u) moves from rank 1 to rank 0 (f₀′=q+Δm, f₁′=f₁−Δm).

**T2 (costs).** 1−cᵢ′ = ρ(1−cᵢ) for i≥1 with ρ:=(1−u′)x′/((1−u)x); c₀′=0. So all positive costs transform by the increasing affine map A_ρ(p):=1−ρ(1−p) fixing 1.

**T3 (record).** Yᵢ′=x′yᵢ ≤ x′=Y₁′: the weak record is preserved.

**T4 (exact scaled mean).** For any seller in these coordinates d=1/q−1−xa (since M=(1−q)−qxa). Hence
d′(u′) = (1/q)·(1−u)/(1−u′) − 1 − (a−u+u′)/(1+R−u′),
an explicit rational function of u′, with
dd′/du′|_{u′=u} = (1/q)/(1−u) − x²(1+r+a).

**T5 (inactivity margin).** θ₁′(1)=(1−x′)⁺ (L1) and S(u′) is inactive-first iff g(u′):=d′(u′)−K(1−x′) ≥ 0 (L2), where 1−x′=(R−u′)/(1+R−u′) and
g′(u) = (1/q)/(1−u) + x²(K−1−r−a).

**Lemma G (root cutoffs conjugate).** For i≥2 with θᵢ(1)>0 and ρ(1−θᵢ(1))<1, θᵢ′(1)=A_ρ(θᵢ(1)); moreover l*(i) is unchanged (qualification Y_l≥Y₊ⁱ is scale-invariant in x).

*Proof.* By L4, θᵢ(1)=max(0,min(cᵢ,1−P_{l*}Y₊ⁱ)). Under the map, Y₊ⁱ′=(x′/x)Y₊ⁱ and P_l′=P_l(1−u′)/(1−u), so P_{l*}′Y₊ⁱ′=ρP_{l*}Y₊ⁱ and 1−P_{l*}′Y₊ⁱ′=A_ρ(1−P_{l*}Y₊ⁱ); likewise cᵢ′=A_ρ(cᵢ). A_ρ is increasing with A_ρ(0)=1−ρ>0 under the hypothesis, so the max/min commute with A_ρ. ∎ (Verified on 586 cutoff checks, 0 mismatches.)

## 5. Insertion-comparison stationarity (proved, with its exception)

Every seller with ≤k costs passes canonical test (D) at λ_k=1−γ_k (definition of γ_k; finite-support/THEOREM.md), so its high test S_high:=Σᵢfᵢ(1−cᵢ)n(θᵢ(1)) ≤ 1 (W(1)=1). At the attaining seller S_high=1 (ADJACENT §2 averaging). Freeze the maximizer choices of the canonical recursion at the original seller (TERMINAL_GLOBAL). For u′ near u the transformed node values v′=A_ρ(v) remain **allowed**: the positive-rank set below each node is preserved (cᵢ′<v′ ⟺ cᵢ<v for i≥1 since A_ρ is increasing; rank 0: 0<v ⟺ 0<v′ locally, as the tree is finite and A_ρ(v)>0 ⟺ ρ(1−v)<1, which holds near u′=u, at the root trivially). By induction up the tree (coefficients fᵢ′(v′−cᵢ′)/E′(v′)≥0), the frozen evaluation B(u′) lower-bounds the modified envelope at the root cutoffs, so

B(u′) ≤ S_high(u′) ≤ 1 for u′ near u, and B(u)=1.

Hence **u′=u is a local maximum of B along the fixed-R path: the left derivative of B at u is ≥0 and the right derivative ≤0** (where they exist). This is the insertion-comparison stationarity inequality available in the inactive branch.

**Exception (barrier B2, precise).** The verbatim transformed tree is a valid frozen certificate only if it has **no rank-1 edges with positive n**. Rank-1 child cutoffs do not conjugate: by L6, θ₁(v)=(c₁−a₁v)/(1−a₁) depends on a₁,c₁ non-affinely, while Lemma G covers only i≥2; their scores (K−d/θ₁(v))⁺ also move non-affinely. By L6, low first leaves with positive n exist exactly at nodes v∈(c₁,v*), and **the clean sub-branch c₁ ≤ d/K has no rank-1 edges at all** — there the stationarity statement above applies verbatim.

## 6. Barriers

- **B1 (unfolding).** The first root leaf is absent (n(θ₁(1))=0 forces Q_{θ₁(1)}=0), so the high equality loses the term z₁n(s) and FIRST_GLOBAL's unfolded identities (its KG=C+δH and Σw(1−h)=a−rH) change: the root rank-1 edge gain g₁=u is missing from G and from the flow sums. The stationarity algebra of FIRST_GLOBAL §2 does not transfer verbatim.
- **B2 (rank-1 edges do not conjugate).** As stated in §5: low first leaves with positive n (nodes v∈(c₁,v*), L6) break the verbatim frozen certificate under the fixed-R map; only the sub-branch c₁≤d/K is clean.
- **B3 (E and M do not conjugate).** q′=q+Δm changes the f₀v term of E and M moves with the mass transfer (T1), so frozen maximizers need not remain maximizers for S(u′); only the lower-bound/allowedness argument of §5 survives, giving one-sided signs rather than the exact two-sided identities FIRST_GLOBAL exploited (its (2)–(4)).
- **B4 (scalar bounds insufficient).** §3: the necessary scalar system is feasible with margin, and the sharpest envelope bound proved here (per-cutoff L7) still exceeds 1 at real branch sellers near the activation boundary (§7). Excluding the branch requires envelope/tree structure beyond these bounds — concretely, the stationarity unfolding blocked by B1–B3, or a sharper envelope bound than L7.

## 7. Numerical evidence (machinery validated)

All numerics use an exact-rational cutoff formula (verified against brute-force reserve sweeps) plus a float grid envelope; the pipeline **reproduces S=1.000000 on the exact k=8, 9, 10 diagonal witnesses** at their odds (and the diagonal cutoffs θᵢ(1)=Uᵢ exactly), so the envelope numerics are trustworthy.

- **Witness perturbation into the branch** (k=8 witness hazards, K=4.5436): lowering x past the inactivity boundary x*=(K+1−1/q)/(K−A)=0.953107 gives S=0.9710 at x=0.955, 0.9712 at 0.96, 0.9518 at 0.99 (all inactive); scaling hazards by f=1.3 at the witness x gives S=0.9319. Entering the branch strictly drops S below 1 along both paths.
- **Seeded hill-climb inside the branch** (m=7, K=4.5436): best S found = 0.9589, always hugging the activation boundary (margin d−Ks≈+0.002) with near-diagonal structure (yᵢ≈0.99). Random branch sellers reach at most S≈0.47. The gap to 1 (≳0.03) does not close in any search.
- **Per-cutoff L7 bound across the boundary** (witness hazards, x varied): on the inactive side the bound is 0.99816 (x=0.9551), 0.99982 (0.9591), then 1.00055 (0.9611), 1.00301 (0.9731) — it excludes the sub-region x∈[x*,≈0.960) of this path (bound<1) but not the deeper branch, confirming B4 quantitatively.

## 8. Reproduction

Scripts (exact rational arithmetic, Python 3; outside the repository, scratch parent directory):
`/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/inactive_toolkit.py` (seller/cutoff/envelope toolkit; L1, L2, cutoff formula vs brute force),
`inactive_transform.py` (T1–T5, derivatives),
`inactive_explore.py` (L4, L5 + random branch scan),
`inactive_path.py` (Lemma G, along-path margins),
`inactive_validate.py` (witness validation S=1.000000),
`inactive_perturb.py`, `inactive_seeded.py`, `inactive_hillclimb.py` (branch sup searches),
`inactive_lemmaI.py`, `inactive_percutoff.py`, `inactive_boundary.py` (L7 and bounds),
`inactive_lemmaHJ.py` (L6 + scalar scan). Run with `python3 -B <script>`.

Verified counts: cutoff formula vs brute force 0 bad; L1 200 sellers 0 bad; L2 vs numerical envelope 60 sellers 0 bad; L4 300 sellers 0 mismatches; L5 0 violations; L6 4200 checks 0 bad; L7 1560 checks 0 violations; T1–T5 300 sellers 0 bad; Lemma G 586 checks 0 bad; witness reproduction S=1.000000 at k=8,9,10.

## 9. What would close the branch

Per §5–§6, the available route is: (a) restrict to the clean sub-branch c₁≤d/K (no rank-1 edges), unfold the frozen certificate there without the first root leaf (B1) and derive the one-sided stationarity signs of §5 as scalar inequalities in (A,r,u,H,…) in the style of FIRST_GLOBAL's scalar contradiction; (b) handle low first leaves by re-deriving their motion via L6 inside the unfolding (B2); (c) sharpen L7 (its slack is exactly the gap between the per-cutoff bound and S, ≈0.03 near the boundary) using the exact single-child recursion on (c₁,c₂] (Lemma J: ψ(t)=K+(f₁(t−c₁)(K−d/θ₁(t))⁺−M)/E(t) with θ₁ explicit by L6). None of these is completed here.
