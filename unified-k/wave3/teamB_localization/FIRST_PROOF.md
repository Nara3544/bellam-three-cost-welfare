# The first transverse sign at a minimizing diagonal

**Claim.** At any minimizing diagonal with k ≥ 8 and K = K_D^(k), the
first adjoint coefficient J₁ satisfies J₁ < 0. Equivalently, the first
transverse derivative ∂S_raw/∂R₁ is strictly positive there (by
PROJECTION_AND_VARIATION.md (7), ∂S_raw/∂R₁ = (q/R₁)·Σ_{i≥2} W_i J_i,
and the scale-stationarity identity of FIRST_IDENTITY.md gives the
first transverse derivative as −qxu·J₁).

**Status.** The moment lower bound (Section 2) and all parameter
constraints (Section 3) are proved. The sufficient inequality
(Section 4) is verified exactly at the k = 8, 9, 10 witnesses
(first_bound.py). A uniform analytic proof over the whole parameter
space is **not** completed; the precise obstacle is stated in
Section 6.

## 1. Setup and the exact identity

Use the diagonal notation of DIAGONAL_TELESCOPING.md §0: hazards
a₁,…,a_m (m = k−1), common profit coordinate x = Y₁ = … = Y_m,
s = 1−x, r = s/x, u = a₁, R = r+u, q = Π(1−a_i), A = Σa_i,
δ = M/(qx) = (1+r)(1/q−1) − A.

Let T = S_raw/(qx). FIRST_IDENTITY.md proves

    J₁ = ∂_r T + H/q + K·W − δ·moment,

where H is the total nonroot tree weight, W = Σ_{v ≥ c₁} w (sum of
tree weights at nodes with value at or above the first positive cost,
including the root w = 1), and

    moment = Σ_{v ≥ c₁} w·(R+ℓ)/(R−uℓ)²,   ℓ = (v−c₁)/(x(1−u)).

At a minimizing diagonal S_raw = 1 and ∂_r S_raw = 0, so ∂_r T = 1/q
( FIRST_IDENTITY.md). Hence

    J₁ = (1+H)/q + K·W − δ·moment.                                          (1)

The goal is J₁ < 0, i.e. δ·moment > (1+H)/q + K·W.

## 2. The moment lower bound (proved)

**Lemma 1.** moment ≥ (R+1)/r² + (W−1)/R.

*Proof.* The root (v = 1, w = 1) has ℓ = (1−c₁)/(x(1−u)). On the
diagonal c₁ = 1−(1−u)x, so 1−c₁ = (1−u)x and ℓ = 1. Its denominator is
z = R−u·1 = r. Contribution: (R+1)/r².

For any other node with v ≥ c₁ we have 0 ≤ ℓ < 1 (since v < 1 for
nonroot nodes). Claim: (R+ℓ)/(R−uℓ)² ≥ 1/R. Cross-multiplying
(positive denominators: R−uℓ ≥ R−u = r > 0):

    R(R+ℓ) − (R−uℓ)² = ℓ[R(1+2u) − u²ℓ] ≥ 0,

because R = r+u ≥ u implies R(1+2u) ≥ u(1+2u) = u+2u² > u² ≥ u²ℓ.
Summing over all nonroot nodes with v ≥ c₁ (total weight W−1) gives
the bound. ∎

By Lemma 1 and (1), a sufficient condition for J₁ < 0 is

    F := δ·[(R+1)/r² + (W−1)/R] − (1+H)/q − K·W > 0.                       (2)

## 3. Parameter constraints (proved from cited sources)

At any minimizing diagonal with k ≥ 8 the following hold.

| # | Constraint | Source |
|---|-----------|--------|
| C1 | δ < K·r (strict activation) | FAMILY-INTERIOR.md Thm 1(1) |
| C2 | A < 9/5 | UNIFORM.md (activation rejection) |
| C3 | K ≤ 91/20 =: κ | UNIFORM.md |
| C4 | 1/q ≥ 1+A+A²/2+A³/6+A⁴/24 | 1/(1−a) ≥ exp(a), Taylor |
| C5 | δ ≥ A²(1+r)/2 | FAMILY-INTERIOR.md (1): d ≥ A²/2, δ = d/x = d(1+r) |
| C6 | H ≥ A/(r+A) | Root children: H ≥ Σ a_i/(r+p_{i−1}) ≥ Σ a_i/(r+A) |
| C7a | H ≤ C/D, C = (1+r)/q, D = K·r−δ | K = (C+δH)/G, G ≥ rH (TRUE-RADIAL.md §2) |
| C7b | H ≤ (K(A+A²/4)−C)/δ | K = (C+δH)/G, G ≤ A+A²/4 (FAMILY-INTERIOR.md (1)) |
| C8 | 1 ≤ W ≤ 1+H | W sums root + subset of nonroot weights |
| C9 | r ≤ K(A+A²/4)/(1+A+A²/2+A³/6) − 1 | C ≤ K·G ≤ K(A+A²/4), C ≥ (1+r)·exp(A) |
| C10 | A ≥ 26/100 | See the quadratic bound below. |

**Proof of C7a/C7b.** TRUE-RADIAL.md §2 gives K = B/L = (C+δH)/G with
G = Σ w_v(r+b_v), b_v ∈ [0,A]. Hence rH ≤ G ≤ (r+A)H and also
A ≤ G ≤ A+A²/4 (FAMILY-INTERIOR.md (1)). From K·G = C+δH:
- G ≥ rH ⇒ K·r·H ≤ C+δH ⇒ H ≤ C/(K·r−δ) = C/D (using C1 for D > 0).
- G ≤ A+A²/4 ⇒ K(A+A²/4) ≥ C+δH ⇒ H ≤ (K(A+A²/4)−C)/δ. ∎

**Proof of C10.** C ≥ exp(A) ≥ 1+A+A²/2 and C ≤ (91/20)(A+A²/4).
The lower polynomial minus the upper polynomial is decreasing
on [0,.26] and is still .033905 at .26. ∎

## 4. Reduction of (2) to a bounded-parameter inequality

In (2), the coefficient of W is δ/R − K. By C1, δ < K·r and R > r, so
δ/R < K·r/R < K; hence δ/R − K < 0 and F is **decreasing** in W.
Using W ≤ 1+H (C8):

    F ≥ δ·(R+1)/r² + δ·H/R − (1+H)(1/q+K).

The coefficient of H is δ/R − (1/q+K) < 0 (since δ/R < K), so F is
**decreasing** in H. Using the tightest upper bound H ≤ H_hi where

    H_hi = min(C/D, (K(A+A²/4)−C)/δ),

we obtain the worst-case lower bound

    F ≥ F_worst := δ·(R+1)/r² − (1/q+K) + H_hi·(δ/R − K − 1/q).          (3)

The parameters (r, u, A, K, q) range over the box defined by C1–C10:
r > 0, u ∈ (0,1), A ∈ [26/100, 9/5], K ∈ (0, 91/20], and q constrained by

    (1+r)/(1+r+K·r+A) < q < min(1/Taylor₆(A), (1+r)/(1+r+A)),

where the lower bound is C1 (strict activation) and the upper bounds
are C4 and δ > 0. Additionally C7b requires K(A+A²/4) > C, i.e.
q > (1+r)/(K(A+A²/4)).

## 5. Exact verification at the witnesses

first_bound.py verifies, in exact rational arithmetic:

1. **Lemma 1** on 45 sample diagonal sellers and 176 (R,u,ℓ)
   combinations for the per-node inequality.
2. **All constraints C1–C10** at the exact k = 8, 9, 10 witnesses
   (breaker/witnesses_k8_9_10.json, canonical_score_exact = 1).
3. **The sufficient inequality (2)** at both ends of each witness's
   K-bracket:

   | k | K | J₁ | δ·[(R+1)/r²+(W−1)/R] − (1+H)/q − K·W |
   |---|---|-----|----------------------------------------|
   | 8 | 4.5436… | −23.418 | +19.757 |
   | 9 | 4.4815… | −26.471 | +21.977 |
   | 10 | 4.4328… | −29.169 | +23.886 |

   The margin is large and grows with k. At all witnesses r ≈ 0.086–0.091
   (small), making δ(R+1)/r² ≈ 35–39 the dominant positive term.

## 6. Obstacle to a uniform proof

A coarse grid scan of F_worst (3) over the box C1–C10 finds regions
where F_worst < 0, e.g. near

    r ≈ 0.41, u ≈ 0.01, A ≈ 0.65, K ≈ 3.88, q ≈ 0.51   (F_worst ≈ −1.28),
    r ≈ 0.61, u ≈ 0.01, A ≈ 0.84, K ≈ 3.88, q ≈ 0.41   (F_worst ≈ −1.02).

In these regions r is moderate (so δ(R+1)/r² is not large) and u is
small. The bounds C7a/C7b on H are too loose there: they allow H up to
≈ 3 while the negative coefficient (δ/R − K − 1/q) ≈ −4 amplifies the
H term. The actual H at a minimizing diagonal is determined by the full
tree recursion and is typically much smaller than C7a/C7b allow.

Three possible routes to close the gap, none completed here:

- **(a) Tighter H bound from tree structure.** Exploit that H is not
  free: H = Σ w_v with w_v determined by the hazard vector. A bound
  using the full recursion (e.g. via TRUE-RADIAL.md §2 pole analysis)
  rather than only G ∈ [rH, (r+A)H] ∩ [A, A+A²/4] may suffice.
- **(b) Radial stationarity K'(r) = 0.** At a minimizing diagonal the
  unique-minimizer theorem of TRUE-RADIAL.md §4 forces
  1/q = Σ_p C_p/(r+p)² with residues C_p of alternating sign. This
  constraint — not used above — may rule out the moderate-r,
  small-u region (small u makes the zero-pole residue C₀ = u(1/q−1−A)
  small, and K''(r) > 0 then forces other positive residues, constraining
  the hazard profile).
- **(c) Uniform lower bound on u = a₁.** If a₁ ≥ u₀ > 0 independently
  of k at every minimizing diagonal, then R = r+u ≥ u₀ keeps
  δ(R+1)/r² large enough. The witnesses show u decreasing
  (0.0476, 0.0412, 0.0363 for k = 8, 9, 10); whether inf_k u > 0 is
  open.

---

### Astra への報告（日本語）

Astra 殿

teamB_localization における「最小化対角線上での第一横断符号 (J₁ < 0,
k ≥ 8)」の証明試行について、現時点での到達点と障害を報告します。

**証明できたこと:**

1. **モーメント下界**（FIRST_PROOF.md §2, Lemma 1）:
   `moment ≥ (R+1)/r² + (W−1)/R` を代数的に証明済み。
   根ノードの寄与がちょうど (R+1)/r² であり、その他各ノードの寄与が
   w/R 以上であることを、(R+ℓ)/(R−uℓ)² ≥ 1/R（ℓ∈[0,1)）から示す。
   この不等式は R(1+2u) > u²（R ≥ u より）から従う。

2. **パラメータ制約 C1–C10**（§3）: FAMILY-INTERIOR.md,
   UNIFORM.md, TRUE-RADIAL.md から導かれる厳密な有理数境界。
   特に H の上界として C7a（H ≤ C/D）と C7b
   （H ≤ (K(A+A²/4)−C)/δ）の二つを証明し、witness では C7b が
  支配的（H_hi ≈ 3.0）であることを確認。

3. **witness での検証**（§5）: k = 8, 9, 10 の厳密 witness において
   J₁ < 0 が大きなマージン（19.8–23.9）で成立することを
   `first_bound.py` で厳密有理数演算により確認済み。

**障害（未解決）:**

制約 C1–C10 のみを用いた worst-case 評価 F_worst（式 (3)）が、パラメータ
空間の一部領域で **負** になることを粗いグリッドスキャンで確認しました。
具体的には `r ≈ 0.4–0.6`（中程度）かつ `u = a₁ ≈ 0.01`（小さい）領域で
F_worst ≈ −1 となります。

原因は、H の上界 C7a/C7b が当該領域で緩すぎることです。これらの上界は
G と H の関係（rH ≤ G ≤ (r+A)H および A ≤ G ≤ A+A²/4）だけから導かれる
ため、実際のツリー構造が課す追加の制約を捉えていません。最小化対角線上
では H はハザードベクトル全体によって一意に決まる量であり、C7a/C7b が
許す上限（≈ 3）より実際にはかなり小さい値を取ります。

**解決の見込みがある三つの方向**（いずれも未完成）:

- **(a)** TRUE-RADIAL.md §2 のポール解析を用い、ツリー再帰の全体構造から
  H のよりタイトな上界を導く。
- **(b)** 動径方向の停留条件 K'(r) = 0（TRUE-RADIAL.md §4 の一意最小化
  定理）を制約として追加する。特に零ポールの残差
  C₀ = u(1/q−1−A) が u に比例することから、u が小さいとき
  K''(r) > 0 を満たすには他の正残差が必要となり、ハザード分布に
  強い制約が入る可能性がある。
- **(c)** 最小化対角線上で a₁ が k に依存しない正の下界を持つことを
  証明する。witness では a₁ が k とともに減少しており
  (0.0476 → 0.0412 → 0.0363)、inf_k a₁ > 0 かどうかは未解決。

いずれの方向も、現状の評価式 (3) だけでは不十分で、ツリー構造または
停留条件からの追加情報が不可欠です。引き続き調査します。
