# TAIL_MOTION.md / verify_tail.py 独立監査

対象: [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md)  
対象 SHA-256: `40a1fa52855ce5c61c664d5862aeaac9ff3ebf8d5a9ae1536e4e7b890fcb7b15`  
対象: [verify_tail.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_tail.py)  
対象 SHA-256: `72e238d824df3801299ec0ca3a01d7ca4bab425ce9f5450d553ca537ea6a94f3`

照合先: [finite-support/THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) (C)–(F)、[TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md)、[EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md)、[HOLE_VARIATION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HOLE_VARIATION.md)、[HAZARD_ROWS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HAZARD_ROWS.md)

## 判定

**妥当。定数の拡張可能性あり（1/10 → 3/25）。**

本文の変分論証・アフィン共役・ホール頑健性・式 (1)(2) の導出・最終スカラー不等式への帰着・検証コードの界の向き、すべてを独立に検証し、反例・符号誤り・界の向きの誤りは見つからなかった。`verify_tail.py` は `PASS 2645` を再現する。

**定数拡張の結果:** 同一の不等式・同一のコード構造のまま、定数 `B = 1/10` を **`B = 3/25 = 0.12`** まで拡張できることを確認した（`PASS 96391`）。閾値は 0.1202 と 0.1205 の間にあり、`B = 601/5000 = 0.1202` でも `PASS 166893` を確認。`B = 0.1205` で初めて失敗する。ボトルネックは `x ≈ 0.945`、`Z ≈ 0.516` の領域で、`x − t(1+1/Z) < 0` により `e` 項が消失し、核心不等式 `D·H + exp(Z)/Z > Kx` がギリギリで成立する点である。

## 1. 記法の照合と基本恒等式

本文の記法を TERMINAL_GLOBAL.md / EXPOSURE.md と突き合わせた:

- `zᵢ = fᵢ(1−cᵢ)/q`, `t = Σ_{0<i<j} zᵢ`, `B = Σ_{i≥j} zᵢ`, `Z = t+B`
- `Q = P_{j−1} = q/F_{j−1}`, `U = 1−Qx > c_{j−1}`, `x = max_{i≥j} Yᵢ`
- `D = E(U)/q = 1−x+t`, `d = M/q = 1/q−1−Z`, `n₀ = n(U)`

以下の恒等式をランダム seller で数値検証した（すべて **PASS**）:

| # | 恒等式 | 件数 | 結果 |
|---|--------|------|------|
| 1 | `E(v)/q = 1+t−(1−v)/Q + Σ_tail gᵢ` (tracked node `v≥U`) | 4558 | ✓ |
| 2 | `c_{j−1} < U < c_j` (strict record at j−1) | 4512 | ✓ |
| 3 | `(v−c_{j−1})F_{j−1} > (v−cᵢ)Fᵢ` for all `i≥j`, `v∈[U,1]` | 57825 | ✓ |
| 4 | `(1−U)F_{j−1} ≥ (1−cᵢ)Fᵢ` for all `i≥j` (bidding U at v=1) | 11614 | ✓ |
| 5 | `exp_lower(z) ≤ exp(z)` on [0,4] (degree-10 Taylor) | 10000 | ✓ |
| 6 | `log_lower(z,r) ≤ log(1+z/r)` (degree-63 atanh) | 10000 | ✓ |

恒等式 1 の導出: `1+t−(1−v)/Q = [q + Σ_{0<i<j}fᵢ(1−cᵢ) − (1−v)F_{j−1}]/q = Σ_{0≤i<j}fᵢ(v−cᵢ)/q`（`c₀=0` を使用）。これに tail の `Σ gᵢ` を加えると `E(v)/q` に一致する。✓

恒等式 2 の導出: `U−c_j = q(Y_j/F_j − x/F_{j−1})`。`Y_j ≤ x` かつ `F_j > F_{j−1}` より `Y_j/F_j < x/F_{j−1}`、故に `U < c_j`。`U > c_{j−1}` は `Y_{j−1} > x` から従う。✓

恒等式 3 の導出: `(v−c_{j−1})F_{j−1} − (v−cᵢ)Fᵢ` の `v` に関する導関数は `F_{j−1}−Fᵢ < 0`。`v=1` で `q(Y_{j−1}−Yᵢ) > 0`。`v` が減少すると差は拡大する。✓

## 2. 任意ホール（tail 内の任意の順序）への頑健性

**主張:** "This argument needs no internal ordering of the tail."（尾部の内部順序は不要）

**検証:** tail 内に任意のホール（bypass、`Yᵢ < max_{l>i} Y_l`）を持つ seller を 2000 件生成し、以下をすべて確認（**2000/2000 PASS**）:

1. `c_{j−1} < U < c_j` が成立
2. preceding contact `c_{j−1}` がすべての `v∈[U,1]` で全 tail bid を厳密に支配
3. `v=1` で bid `U` が全 tail bid を弱く支配
4. アフィン共役が acceptance を保存
5. reserve `R < U` での最適 bid が全 tail rank を miss する（カットオフ `≥ U`）

**論証の確認:** アフィン写像 `φ(p) = 1−(1+ε)(1−p)` は全 tail cost に一様に適用される。`φ` は狭義単調増加なので `cᵢ ≤ p ⟺ φ(cᵢ) ≤ φ(p)` が tail 内の順序によらず成立する。preceding contact の支配も `Y_{j−1} > x ≥ Yᵢ` のみを使用し、tail 内部の `Yᵢ` の順序には依存しない。したがってホールの存在は論証に影響しない。✓

## 3. アフィン凍結引数運動（タイ含む）の監査

**主張:** tracked node（`v ≥ U`）を `φ(v) = 1−(1+ε)(1−v)` で動かし、tail cost も `φ` で動かすと、`U` より右側の入札問題全体が `φ` で共役になる。利潤は `1+ε` 倍、acceptance は不変、タイルールも不変。

**検証（適応的 ε で 18312/18312 PASS）:**

- **Acceptance 保存:** `F_new(φ(p)) = F(p)` for `p ≥ U`。prefix cost は `< c_{j−1} < U` で不動、tail cost は `φ` で変換され `φ(cᵢ) ≤ φ(p) ⟺ cᵢ ≤ p`。✓
- **利潤スケーリング:** `(φ(v)−φ(p))·F_new(φ(p)) = (1+ε)(v−p)·F(p)`。`φ(v)−φ(p) = (1+ε)(v−p)` より。✓
- **タイルール不変:** 利潤が一様に `(1+ε)` 倍されるので最大化 bid の集合は不変。acceptance も不変なので adverse tie（最小 acceptance）は同じ bid を選ぶ。✓

**ε の feasible 範囲:** 本文は "for small positive ε" と明示している。数値検証では以下の 2 条件が必要であることを確認:

1. `ε < (U−c_{j−1})/(1−U)` — tracked node が `c_{j−1}` 上に留まる
2. `ε ≤ (c_j−U)/(1−c_j)` — untracked node が最初の tail cost 下に留まる

両方とも `c_{j−1} < U < c_j` より正であり、十分小さい ε で成立する。固定 `ε=0.01` では条件 1 を違反する seller が存在することを確認（これは本文の主張の反例ではなく、"small positive ε" の定量化である）。✓

**境界 `θᵢ(v) = U` の処理:** "including if it equals U" — `φ` は `[U,1]` 上の同相写像であり、`θᵢ(v) = U` のタイケースでも共役は `φ(U)` に写る。`φ(U) < φ(c_j)` は `U < c_j` と `φ` の単調性から従う。✓

**Prefix child の feasibility:** "A decrease in parent value only expands the earlier missed sets by monotonicity of acceptance." — THEOREM.md の tie lemma（`v' < v` なら `v'` の最適 bid の slope は `v` のすべての最適 bid の slope 以下）により、parent value の減少は missed set を拡大するのみ。frozen child argument は引き続き allowed。✓

## 4. 式 (2) のフロー相殺と導関数評価

**式 (2):** `D W ≤ Σ_tracked w[1+t−(1−v)/Q] ≤ B`

- `E(v)/q = 1+t−(1−v)/Q + Σ_tail gᵢ ≥ 1+t−(1−v)/Q`（`gᵢ ≥ 0` より）✓
- `D = E(U)/q ≤ E(v)/q` for `v ≥ U`（`E` の単調性）✓
- フロー相殺: tracked edge の入出力が相殺され、untracked child は差を減らす方向にのみ寄与。root tail gain の和が `B`。✓

**局所ソースの恒等式（核心）:**

```
(K−n(v))(E(v)/q−1−t) + Σ_all gᵢnᵢ − Σ_prefix zᵢnᵢ
    = d − (K−n(v))(1+t) − Σ_prefix zᵢnᵢ
```

**独立導出:** THEOREM.md (C) の正規化形より、最大化点 `v` で:

```
n(v)·E(v) = K·E(v) − m + Σᵢ Δᵢ(v)·n(Tᵢ(v))
(K−n(v))·E(v)/q + Σ_all gᵢnᵢ = d        (★)
```

(★) を局所ソースに代入:
```
LS = (K−n(v))(E(v)/q) − (K−n(v))(1+t) + Σ_all gᵢnᵢ − Σ_prefix zᵢnᵢ
   = [(K−n(v))E(v)/q + Σ_all gᵢnᵢ] − (K−n(v))(1+t) − Σ_prefix zᵢnᵢ
   = d − (K−n(v))(1+t) − Σ_prefix zᵢnᵢ
```
本文の式と完全に一致。✓

**注意:** 本文の `Σ gᵢnᵢ` は**全子**（prefix + tail）にわたる和である。tail gain の微分が `gᵢ`、prefix gain の微分が `gᵢ−zᵢ` であることと整合する: `Σ_all gᵢnᵢ − Σ_prefix zᵢnᵢ = Σ_tail gᵢnᵢ + Σ_prefix(gᵢ−zᵢ)nᵢ`。✓

**不等式チェーン:**

```
LS ≥ d − K(1+t) + n₀           (nᵢ ≤ n(v), Σ_prefix zᵢ = t, n(v) ≥ n₀ を使用)
   ≥ −Kx + (x−t)n₀             (n₀ ≥ K−d/D を使用)
```

- 1 つ目: `n(v)(1+t) − Σ_prefix zᵢnᵢ ≥ n(v)(1+t) − t·n(v) = n(v) ≥ n₀`。✓
- 2 つ目: `n₀ ≥ K−d/D` は `v=U` で (★) を評価し `Σ gᵢnᵢ ≥ 0` より `(K−n₀)D ≤ d` から従う。代入すると `d + K(x−1−t) + n₀D ≥ d + K(x−1−t) + (KD−d) = K(x−1−t+D) = 0`（`D = 1−x+t` より）。✓

**式 (1) への帰着:** 微分 `dS/dε ≤ 0`（最適性）より:

```
0 ≥ dS/dε = B·n̄ + B·H + Σ_tracked w·LS_v
         ≥ B·n̄ + B·H + W·(−Kx + (x−t)n₀)
```

`−Kx+(x−t)n₀ ≥ 0` なら `dS/dε > 0` で矛盾。故に `Kx > (x−t)n₀`（正）。これを用いて (2) の `W ≤ B/D` を代入:

```
B(n̄+H) ≤ W·(Kx−(x−t)n₀) ≤ (B/D)·(Kx−(x−t)n₀)
D(H+n̄) + (x−t)n₀ ≤ Kx        (1)
```

✓

## 5. 最終スカラー不等式への帰着

(1) `D(H+n̄) + (x−t)n₀ ≤ Kx` から:

```
D·H + D·n̄ + (x−t)n₀ ≤ Kx
D·H + D(n₀+e) + (x−t)n₀ ≤ Kx                    (n̄ = n₀+e)
D·H + n₀(D+x−t) + D·e ≤ Kx
D·H + n₀ + D·e ≤ Kx                             (D = 1−x+t)
```

高値等式より `1/q ≤ Z·n̄ − t·e = Z·n₀ + (Z−t)e`、かつ `1/q ≥ exp(Z)`:

```
n₀ ≥ exp(Z)/Z − (1−t/Z)e
```

代入:
```
D·H + exp(Z)/Z − (1−t/Z)e + D·e ≤ Kx
D·H + exp(Z)/Z + e(D−1+t/Z) ≤ Kx
D·H + exp(Z)/Z − e(x−t(1+1/Z)) ≤ Kx          (D−1+t/Z = t(1+1/Z)−x)
Kx ≥ D·H + exp(Z)/Z − [x−t(1+1/Z)]₊·e
```

各ステップを代数的に検証。✓

**`e` の上界:** `1/q ≤ Z·n̄ − t·e ≤ Z(K+1) − t·e` より `e ≤ [(K+1)Z−exp(Z)]/t`。`e ≥ 0` は tail cutoff が `≥ U`（故に `n(θᵢ(1)) ≥ n(U) = n₀`）から従う。✓

## 6. verify_tail.py の監査

`python3 -B verify_tail.py` を実行し **`PASS 2645` を再現** ✓

**コードの論理構造:**
- 箱 `(z,Z)×(x,X)` は `Z∈[z,Z]`, `x∈[x,X]` を表す
- `check()` が True を返す箱は最終不等式と厳密に矛盾（棄却可能）
- False の箱は最長辺（Z 次元を 4 倍重み）で二分、辺長 `< 1/100000` で `ValueError`（fail-loud）✓
- 初期箱 `Z∈[0,4], x∈[0,1]` は全 feasible パラメータを覆う（`Z < 4` は TERMINAL_GLOBAL より、`x < 1` は `Yᵢ < 1` レジームより）✓

**各界の向きの検証:**

| 界 | コード | 方向 | 検証 |
|-----|--------|------|------|
| `exp(Z)` 下界 | `exp_lower(z)` (degree-10 Taylor) | `≤ exp(Z)` | 10000/10000 PASS |
| `log(1+Z/(1−x))` 下界 | `log_lower(z,1−x)` (degree-63 atanh) | `≤ log` | 10000/10000 PASS |
| `D = 1−x+t` 下界 | `1−X+t` | `≤ D` | `X≥x`, `t` は下界 ✓ |
| `exp(Z)/Z` 下界 | `inv/Z` | `≤ exp(Z)/Z` | `inv≤exp(z)≤exp(Z)`, `Z` は上界 ✓ |
| `[x−t(1+1/Z)]₊` 上界 | `max(0,X−t*(1+1/Z))` | `≥ [·]₊` | `X≥x`, `t` 下界, `1/Z` 下界 ✓ |
| `e` 上界 | `diff=((K+1)Z−inv)/t` | `≥ e` | 分子は上界、分母は下界 ✓ |
| `Kx` 上界 | `K*X` | `≥ Kx` | `X≥x` ✓ |

**ガードの検証:**
- `inv > (K+1)*Z` → `exp(Z)/Z > K+1 ≥ N`，infeasible。✓
- `inv−1−Z ≥ K*(1−x)` → `exp(Z)−1−Z ≥ K(1−x)`，first branch activation に反する。✓
- `z ≤ B` → `t = z−B ≤ 0` の可能性があり棄却不能、分割。✓

**`D_lo ≥ 0` の確認:** `D_lo = 1−X+t`。`X ≤ 1`（初期箱 `[0,1]` の分割）かつ `t > 0`（ガード `z > B` より）なので `D_lo > 0`。✓

**`diff ≥ 0` の確認:** 第 1 ガードを通過した箱では `inv ≤ (K+1)*Z` なので `diff ≥ 0`。✓

**零除算の安全性:** `Z > 0`（`[0,0]` 箱は分割から生じない）、`t > 0`（ガード）、`1−x > 0`（`x` 下端は dyadic 分割で `< 1`）✓

## 7. 定数の拡張（1/10 → 3/25）

**結果:** 同一の不等式・同一のコード構造のまま、`B = 1/10` を **`B = 3/25 = 0.12`** に拡張できる。

| B | 値 | 結果 | 箱数 |
|---|-----|------|------|
| 1/10 | 0.1000 | PASS | 2645 |
| 11/100 | 0.1100 | PASS | 5107 |
| 1/9 | 0.1111 | PASS | 5587 |
| **3/25** | **0.1200** | **PASS** | **96391** |
| 601/5000 | 0.1202 | PASS | 166893 |
| 241/2000 | 0.1205 | FAIL | 81706 |
| 1/8 | 0.1250 | FAIL | 6907 |

**前提条件の確認（B=3/25）:**
- `Z ≥ 1/(K+1) = 20/111 ≈ 0.180 > 3/25 = 0.12` ✓
- `t = Z−B ≥ 20/111 − 3/25 ≈ 0.060 > 0` ✓
- コードの変更は `B=Q(1,10)` → `B=Q(3,25)` の 1 行のみ

**ボトルネックの解析:** `B=0.1205` で最初に失敗する箱は `Z≈0.518`, `x≈0.941`。この点では `x−t(1+1/Z) < 0` であり `max(0,·)` 項が消失する。したがって `e` の上界はボトルネックではなく、核心不等式

```
(1−x+t)·log(1+Z/(1−x)) + exp(Z)/Z > Kx
```

がギリギリで成立する点が限界である（`B=0.121` で LHS−RHS ≈ −4.1×10⁻⁷）。

**さらなる拡張の方向性:**
1. **H 下界の強化:** `H ≥ log(1+Z/(1−x))` は TERMINAL_GLOBAL の左矩形和から来る。TAIL_MOTION の設定（`j−1` での strict record）ではブロック構造が異なり、より強い H 下界が得られる可能性がある。
2. **`n₀` 下界の組合せ:** 現在は `n₀ ≥ exp(Z)/Z − (1−t/Z)e` のみを使用。`n₀ ≥ K−d/D` との組合せで強化できる可能性がある（ただしボトルネック点では後者の方が弱い）。
3. **式 (1) の強化:** `LS_v ≥ d−K(1+t)+n₀` の評価で `nᵢ ≤ n(v)` と `n(v) ≥ n₀` を使用しているが、tracked node の具体的構造を使えばよりタイトな評価が得られる可能性がある。

## 8. 留保

1. **Unfolding 恒等式の再導出:** 式 (1) の導出におけるフロー相殺（`∂T/∂d = −H` 型）は HAZARD_ROWS.md と同型のフレームワーク恒等式に依拠する。本レビューでは (★) `(K−n(v))E(v)/q + Σ_all gᵢnᵢ = d` を THEOREM.md (C) から独立に導出して検証したが、ツリー全体にわたる unfolding の完全な再導出は行っていない。
2. **Frozen certificate の存在:** TERMINAL_GLOBAL の "fix a maximizing certificate" に依拠する。最大化引数の選び方が一意でない場合の任意選択に対する頑健性は、本文の構成に依拠している。
3. **外部依存は再証明していない:** THEOREM.md (B)–(F)、ADJACENT.md §2、EXPOSURE.md、TERMINAL_GLOBAL.md の結果（`H ≥ log(1+Z/(1−x))`、`1/q ≥ exp(Z)`、`Z < 4`、`exp Z−1−Z < K(1−x)`）は引用元として整合性を確認したのみで、再証明していない。
4. **定数拡張は検証コードレベル:** `B=3/25` への拡張は verify_tail.py の定数変更で確認した。TAIL_MOTION.md 本文の "1/10" を "3/25" に置き換えた版の正式な検証は今後の作業である。
5. **生きた文書である点:** 本レビューは上記の SHA-256 の版に対するものである。以降の変更があれば再レビューが必要。

## 再現方法

```
cd …/unified-k/wave3/teamB_localization
python3 -B verify_tail.py        # PASS 2645 を確認
```

定数拡張の確認（`B=3/25`）:
```
# verify_tail.py の B=Q(1,10) を B=Q(3,25) に変更して実行
python3 -B verify_tail.py        # PASS 96391 を確認
```

---

### 日本語サマリー

**判定: 妥当。定数は 1/10 から 3/25 へ拡張可能。**

TAIL_MOTION.md は、`Y_{j−1} > x = max_{i≥j} Yᵢ` を満たす strict record が存在するとき、正規化された tail gain `B = Σ_{i≥j} zᵢ > 1/10` を証明する。監査の結果、反例・符号誤り・界の向きの誤りは見つからなかった。

**確認した核心部分:**

1. **任意ホールへの頑健性:** tail 内に任意の bypass を持つ 2000 seller で 5 つの構造主張をすべて検証（2000/2000 PASS）。アフィン写像 `φ` が全 tail cost に一様適用されるため、tail 内部の `Yᵢ` の順序は論証に影響しない。

2. **アフィン凍結引数運動（タイ含む）:** `φ(p) = 1−(1+ε)(1−p)` による共役が acceptance を保存し、利潤を `(1+ε)` 倍し、adverse tie ルールを不変にすることを 18312/18312 で確認。ε の feasible 範囲 `ε < (U−c_{j−1})/(1−U)` と `ε ≤ (c_j−U)/(1−c_j)` を特定。境界 `θᵢ(v)=U` のタイケースも共役で正しく処理される。

3. **式 (1)(2) の導出:** 局所ソースの恒等式 `(K−n(v))(E(v)/q−1−t) + Σ_all gᵢnᵢ − Σ_prefix zᵢnᵢ = d − (K−n(v))(1+t) − Σ_prefix zᵢnᵢ` を THEOREM.md (C) から独立に導出して検証。鍵は `(K−n(v))E(v)/q + Σ_all gᵢnᵢ = d`（正規化された canonical recursion）。不等式チェーン `LS ≥ d−K(1+t)+n₀ ≥ −Kx+(x−t)n₀` の各ステップを代数的に確認。

4. **verify_tail.py:** `PASS 2645` を再現。全 7 つの界の向き（exp 下界、log 下界、D 下界、exp(Z)/Z 下界、正部の上の界、e 上界、Kx 上界）を数値検証しすべて正しい方向。ガード条件・零除算安全性・fail-loud 構造も健全。

**定数拡張の結果:** 同一コード構造のまま `B=1/10` → `B=3/25=0.12` に拡張可能（`PASS 96391`）。閾値は 0.1202–0.1205 の間。ボトルネックは `x≈0.94`, `Z≈0.52` で `x−t(1+1/Z)<0` により `e` 項が消失し、核心不等式 `D·H+exp(Z)/Z > Kx` がギリギリになる点。さらなる拡張には H 下界の強化または式 (1) のタイト化が必要。

**留保:** (i) ツリー全体の unfolding 恒等式の完全な再導出は未実施（局所恒等式 (★) は独立導出済み）;( (ii) frozen certificate の最大化引数任意選択への頑健性は本文の構成に依拠;(iii) 外部定理は再証明していない;(iv) `B=3/25` 版の TAIL_MOTION.md 本文の正式検証は今後の作業。
