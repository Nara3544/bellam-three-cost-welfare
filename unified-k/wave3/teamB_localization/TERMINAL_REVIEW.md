# TERMINAL_GLOBAL.md / verify_terminal.py 独立監査

対象: [TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md)  
対象 SHA-256: `5376ee96a215f2f13705a91fbb3c477f924f0d7993c726f213b6dffe143209cd`  
対象: [verify_terminal.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_terminal.py)  
対象 SHA-256: `b0c42637d6f31395f881c5586da45dea3c479c46af39d431a66b01aefcdc565b`

照合先: [finite-support/THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) (B)–(F)、[continuous/ADJACENT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/ADJACENT.md) §2、[EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md)、[HOLE_VARIATION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HOLE_VARIATION.md)、[HAZARD_ROWS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HAZARD_ROWS.md)、[HYBRID.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HYBRID.md)、[UNIFORM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/UNIFORM.md)、[ENDPOINT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ENDPOINT.md)

## 判定

**条件付きで妥当。** 本文の代数恒等式・カットオフブロック構造（ホール含む）・H 下界・不等式 (2) への帰着・検証コードの界の向き、すべてを独立に検証し、反例・符号誤り・界の向きの誤りは見つからなかった。`verify_terminal.py` は `PASS 6363` を再現し、コードの論理（有理数分割・fail-loud・全界の方向）は健全である。

留保: (i) 式 (1) の導出と「top price を動かす」節の微分評価は、フレームワークのツリー恒等式（∂T/∂d = −H の unfolding、HAZARD_ROWS.md と同型）に依拠しており、本レビューではその unfolding 自体を完全には再導出していない（代数的一貫性と数値検証は確認）; (ii) `n(θ₁(1))=0`（第一高枝が非活性）のケースは本文が明示的に未解決としている; (iii) 外部定理（THEOREM.md, ADJACENT.md, EXPOSURE.md, UNIFORM.md）は再証明していない。

## 1. 記法の照合と基本恒等式

本文の記法を EXPOSURE.md / ADJACENT §2 と突き合わせた。重要な点として、本文の `b=f_m` は**質量**であり、EXPOSURE.md の `b=θ_m(1)`（カットオフ）とは別物である。本文の `U=1−Px` が EXPOSURE のカットオフ `b` に一致することを確認した:

- `P = q/(1−b) = f₀/F_{m−1}`, `x = Y_m = (1−c_m)/q`（`F_m=1`, `P_m=q` より）
- `U = 1−Px = 1−(1−c_m)/(1−b) = 1−(1−c_m)/F_{m−1} = θ_m(1)` ✓
- `U > c_{m−1}` は EXPOSURE の `Y_{m−1}≥Y_m` から従う ✓

以下の恒等式をランダム seller 20,000 件で数値検証した（**20,000/20,000 PASS**）:

| # | 恒等式 | 結果 |
|---|--------|------|
| 1 | `D = E(U)/q = 1−x+Z−bx` | ✓ |
| 2 | `d = M/q = 1/q−1−Z` | ✓ |
| 3 | `Z−bx = Σ_{0<i<m} zᵢ` | ✓ |
| 4 | `z_m = bx` | ✓ |
| 5 | `U = 1−(1−c_m)/(1−b)` | ✓ |
| 6 | `Z ≥ bx`（`z_m=bx` が Z の項） | ✓ |
| 7 | `1/q ≥ exp(Z)`（全 `Yᵢ<1` のとき） | ✓ |
| 8 | `D+xP ≥ 1`（`Y_{m−1}≥Y_m` のとき） | ✓ |
| 9 | `Z−bx ≥ (1−q−b)(1−c_{m−1})/q`（同上） | ✓ |
| 10 | `(1−q−b)(1−c_{m−1})/q ≥ (1−P)x`（同上） | ✓ |

## 2. 「すべての variation」の監査

本文は二つの変分を用いる:

**(a) b 変分（質量移動）:** `b=f_m` を動かし、`x` と `c_m` 未満の条件付き法を固定する。`q=(1−b)·q̂`（`q̂` 固定）なので `P=q/(1−b)=q̂` は不変、したがって `U=1−Px` も不変。`c_m=1−qx` は動く。`d=M/q=1/q−1−Z` の微分 `d'=1/[q(1−b)]−x` を導出確認 ✓（`dq/db=−q/(1−b)`, `dZ/db=x` より）。

高値での利潤比較 `(1−cᵢ)Fᵢ = qYᵢ` は、`i<m` では `Fᵢ` と `q` がともに `(1−b)` でスケールするので `Yᵢ` 不変、`i=m` では `qY_m=qx` も `q` に比例するので比較 `Yᵢ/x` 不変。よって厳密ギャップ `Y_{m−1}>Y_m` が保たれ、すべての高カットオフ `θᵢ(1)` が固定される ✓。下位のツリー引数はすべて `≤U<c_m` なので、そのカットオフと正規化利得も固定 ✓。

**(b) x 変分（top price 移動）:** 質量固定で `x=Y_m` を増加（`c_m=1−qx` が減少）。`d` は速度 `b` で減少 ✓（`dc_m/dx=−q`, `dM/dx=−bq`, `dd/dx=−b`）。厳密ギャップは十分小さい増加で保たれる ✓。

選ばれた top child が `U` 未満なら証明書全体が feasible のままでスコアが速度 `qb(N+H)>0` で増加し矛盾、そうでなければ child を `U` とともに速度 `−P` で動かす（`dU/dx=−P`）✓。`U>c_{m−1}` は微小増加で保たれる ✓。子孫の feasibility は「値が下がればカットオフは弱く上がる」（THEOREM.md の tie lemma: `v'<v` なら `v'` の最適 bid の slope は `v` のすべての最適 bid の slope 以下）から従う ✓。

## 3. カットオフブロック（ホール・任意選択での等号含む）の監査

「 successive suffix records 」による分割を独立に実装し、直接的な reserve スキャンで `θᵢ(1)` を計算して照合した。**証明のレジーム（全 `Yᵢ<1`）では 101/101 PASS**（レジーム外のランダム seller は `Yᵢ≥1` となるため対象外）。

ブロック `{j,…,l}`（`l` は `≥j` で `Y` を最大化する最初の rank）について:

- **カットオフの等号:** ブロック内の全 `i` について `θᵢ(1) = 1−qY_l/F_{j−1}` ✓（数値確認 101/101）。導出: reserve `R∈[c_{j−1},c_j)` では最適 bid は `R` 自身（利潤 `(1−R)F_{j−1}`）か `c_l`（利潤 `qY_l`）のいずれか、等号点 `R*=1−qY_l/F_{j−1}` がカットオフ。
- **区間 `[c_{j−1},c_j)` への帰属:** 下界は `Y_{j−1}≥Y_l`（前ブロックの record）から、上界 `R*<c_j` は `qY_l ≥ qY_j > qY_j(1−a_j) = (1−c_j)F_{j−1}` から従う ✓（`j=1` は `Y_l<1` による正値性）
- **ホール（bypass）への頑健性:** 分割は `Y` の任意の順序に対して定義され、ブロック内では `Y_k<Y_l`（`j≤k<l`）でもカットオフは共通。`HOLE_VARIATION.md` の (N1)–(N3) と整合的であり、順序仮定なしで成立することを確認 ✓
- **adverse tie:** 等利潤時は最小受理確率が選ばれ、カットオフの片側性と整合 ✓

**`E/q` at the cutoff:** `E(R*)/q = 1−Y_l+Σ_{i<j}zᵢ ≤ 1−x+Σ_{i<j}zᵢ` を代数的に導出確認 ✓（`Y_l≥Y_m=x` より）。

**H 下界 `H≥log(1+Z/(1−x))`:** 各ブロックの第一レベル子の重み和 `Σ_{i=j}^l zᵢ/(E(θᵢ)/q)` について、真の maximizer 引数 `u_i≤θᵢ(1)=R*` により `E(u_i)≤E(R*)` なので重みは `≥ zᵢ/(1−x+Σ_{k<j}z_k)`。これは減少関数 `1/(1−x+t)` の**左矩形和**であり、減少関数では左矩形和は積分を**過大評価**する。したがって `H ≥ 左矩形和 ≥ ∫₀^Z dt/(1−x+t) = log(1+Z/(1−x))` ✓。数値確認: 左矩形和 ≥ 積分 が **103/103 PASS**。

## 4. 正規化微分とスカラー証明の監査

**式 (1) の内部整合性:** 二つの形 `0=−1/(1−b)+qxN−qHd'` と `N=(1+H)/(qx(1−b))−H` が `d'=1/[q(1−b)]−x` のもとで代数的に一致することを確認 ✓。

**H の係数の非負性（コードの正当性の鍵）:** `N = 1/(qx(1−b)) + H·(1/(qx(1−b))−1)`。`q<1`, `x<1`, `1−b<1` より `qx(1−b)<1` なので係数 `1/(qx(1−b))−1 > 0`。よって `N` は `H` について狭義増加であり、下界 `H_code≤H` を両方の箇所に代入してよい ✓。本文の "The coefficient of H in (1) is nonnegative" はこの意味で正しい。

**`D(N+H) ≤ x(K−PN)` から (2) への帰着:**
```
D(N+H) ≤ x(K−PN)
⇒ DN + DH ≤ Kx − xPN
⇒ N(D+xP) + DH ≤ Kx
⇒ N + DH ≤ Kx          (D+xP≥1, N≥0 より)
⇒ N + (1−x+Z−bx)H ≤ Kx   (2)
```
各ステップを代数的に検証 ✓（10,000 ランダム点で恒等式確認）。`D+xP≥1` は `Z−bx≥(1−P)x`（恒等式 9,10）から従う ✓。

**微分評価の界:**
```
[(K−N)(1−b) + Σ_{0<i<m} fᵢn(θᵢ(U))]/E(U) ≤ [K(1−b)−qN]/E(U)
```
これは `Σ_{0<i<m} fᵢn(θᵢ(U)) ≤ N(1−b−q) = N·Σ_{0<i<m}fᵢ` に帰着され、`n(θᵢ(U))≤n(U)=N`（envelope の単調性）から従う ✓。`K−N` の符号に依存しない代数恒等式であることを確認 ✓。

**`Z<4` の導出:** `N≥1/(qZ)≥exp(Z)/Z`、`N≤K+1≤111/20=5.55`、`exp(4)/4≈13.65>5.55`、`exp(Z)/Z` は `Z≥1` で増加 → `Z≥4` なら矛盾 ✓。初期箱 `Z∈[0,4]` は全 feasible 点を覆う ✓。

**`N≥1/(qZ)` の導出:** high equality `Σfᵢ(1−cᵢ)n_K(θᵢ(1))=1` と `θᵢ(1)≤U`（nested cutoffs）、`n_K` 単調性より `1 ≤ N·Σfᵢ(1−cᵢ) = NqZ` ✓。

**`1/q≥exp(Z)` の導出:** `Yᵢ<1` より `zᵢ=aᵢYᵢ<aᵢ`（`aᵢ=fᵢ/Fᵢ`）、`1/q=Π(1−aᵢ)^{−1}≥exp(Σaᵢ)>exp(Z)` ✓。

**`Yᵢ<1` の導出:** `n(θ₁(1))>0` より `θ₁(1)>0`、`R∈(0,θ₁(1))` で rank 1 が miss され最適 bid `p<c₁` の利潤 `(1−p)q<q` が全 `cᵢ` bid の利潤 `(1−cᵢ)Fᵢ=qYᵢ` 以上 → `Yᵢ<1` ✓。

## 5. verify_terminal.py の監査

`python3 -B verify_terminal.py` を実行し **`PASS 6363` を再現** ✓（本文の記述と一致）。

**コードの論理構造:**
- 箱 `(z,Z)×(x,X)×(b,B)` は `Z∈[z,Z]`, `x∈[x,X]`, `b∈[b,B]` を表す
- `check()` が True を返す箱は (2) と厳密に矛盾する（棄却可能）
- False の箱は最長辺（x 次元を 4 倍重み）で二分、辺長 `<1/100000` で `ValueError`（fail-loud）✓
- 初期箱 `[0,4]×[0,1]×[0,1]` は全 feasible パラメータを覆う ✓

**各界の向きの検証**（feasible なランダム点 98 件で数値確認、**98/98 PASS**）:

| 界 | コード | 方向 | 根拠 |
|-----|--------|------|------|
| H 下界 | `logarithm(z,1−x)` | `≤ H` | atanh 級数の正項打ち切り（次数 51）は下界、`Z,z`・`x` の単調性で箱内最小点評価 ✓ |
| `1/q` 下界 | `exponential(z)` | `≤ 1/q` | 次数 8 Taylor 多項式は `exp(z)` の下界、`1/q≥exp(Z)≥exp(z)` ✓ |
| N 下界 (i) | `inv/Z` | `≤ N` | `inv≤exp(Z)`, `1/Z_hi≤1/Z` より `inv/Z_hi≤exp(Z)/Z≤N` ✓ |
| N 下界 (ii) | `(1+H)*inv/X/(1−b)−H` | `≤ N` | `N` は `H` 増加・`x` 減少・`q` 減少・`b` 増加、各変数を下界側に置換 ✓ |
| D 下界 | `1−X+max(0,z−B*X)` | `≤ D` | `1−x≥1−X`, `Z−bx≥max(0,z−B·X)`（`Z−bx≥0` かつ `≥z−B·X`）✓ |
| RHS 上界 | `K*X` | `≥ Kx` | `X≥x`, `K>0` ✓ |

**`D_lo·H_lo ≤ D·H` のケース分析:** `D≥0` 常に成立。`D_lo≥0` なら `0≤D_lo≤D` かつ `0≤H_lo≤H` より積も順序保存、`D_lo<0` なら `D_lo·H_lo≤0≤D·H` ✓。いずれの場合もコードの LHS 下界は正当。

** feasibility ガード:** `if not X`（`x=0` は `Y_m>0` に反し infeasible）、`if b>=1`（`f_m<1` に反する）、`if b*x>Z`（`Z≥bx` に反する）— いずれも実際のパラメータを含まない箱の棄却として正当 ✓。

**零除算の安全性:** `Z_hi>0` 常に成立（`[0,0]` 箱は分割から生じない）、`X>0` はガード済み、`1−b_lo>0` はガード済み、`logarithm` の `y=z/(z+2(1−x))` は `x_lo<1`（dyadic 分割で `x_lo` は常に `<1`）より分母正 ✓。

**`K=91/20` の一様性:** 実際の `K≤91/20` であり、`K` を大きくすると (2) の RHS `Kx` が増えて矛盾しにくくなる方向なので、`K=91/20` で矛盾を示せれば全 `K≤91/20` で矛盾する ✓。

## 6. 数値による独立確認（証明の代替ではない）

- 10 個の代数恒等式: ランダム seller **20,000/20,000 PASS**
- ブロックカットオフ公式 `θᵢ(1)=1−qY_l/F_{j−1}`（`Yᵢ<1` レジーム）: **101/101 PASS**
- 左矩形和 ≥ `∫dt/(1−x+t)`: **103/103 PASS**
- コードの界の向き（feasible 点）: **98/98 PASS**
- `D(N+H)≤x(K−PN)` ⇒ (2) の代数チェーン: **10,000 点で恒等式確認**
- `H_code ≤ log(1+Z/(1−x))`: **10,000/10,000 PASS**
- `inv_code ≤ exp(Z)`: **10,000/10,000 PASS**

これらは任意 seller に関する補助検査であり、attaining pair に固有の主張（stationarity、frozen certificate の等号 `L=1`、近傍での high test `≤1`）や外部定理の証明を数値で置き換えるものではない。

## 留保

1. **Unfolding 恒等式の再導出未完了:** 式 (1) の導出における `∂T/∂d = −H`（正規化微分）と、「top price を動かす」節の微分評価 `[(K−N)(1−b)+Σfᵢn(θᵢ(U))]/E(U)` の導出は、フレームワークのツリー再帰の unfolding に依拠する。HAZARD_ROWS.md の同型の恒等式（"In every nonroot equation δ contributes −δ'… Unfolding gives the displayed sum minus Hδ'"）と整合的であり、代数的一貫性と数値検証は確認したが、unfolding 自体の完全な再導出は本レビューでは行っていない。
2. **非活性第一高枝は未解決:** `n(θ₁(1))=0` のケースは本文が明示的に open としている。主結果 `Y_{m−1}=Y_m` は `n(θ₁(1))>0` の下でのみ証明される。
3. **外部依存は再証明していない:** finite-support/THEOREM.md (B)–(F)、continuous/ADJACENT.md §2（one-high buyer の存在と high equality）、EXPOSURE.md（`Y_{m−1}≥Y_m`、`b=1−(1−c_m)/F_{m−1}`）、UNIFORM.md（`K≤91/20` の witness）、`N≤K+1` の界 — これらは引用元として整合性を確認したのみで、再証明していない。
4. **Frozen certificate の feasibility:** 変分のもとで「選ばれた引数が allowed のまま」であることの確認は、本文が各ケースで行っている（top child が `U` 未満かどうかで場合分け）。この場合分けが網羅的であることは確認したが、canonical recursion の maximizer 選択が一意でない場合の任意選択（"arbitrary selection"）に対する頑健性は、本文の "fix a maximizing argument" という構成に依拠しており、すべて の maximizer 選択について同時に成り立つことの完全な検証はしていない。
5. **生きた文書である点:** 本レビューは上記の SHA-256 の版に対するものである。以降の変更があれば再レビューが必要。

## 再現方法

```
cd …/unified-k/wave3/teamB_localization
python3 -B verify_terminal.py        # PASS 6363 を確認
```

独立チェッカー（セッション scratch の /tmp、repo 外）:
`/tmp/verify_terminal_identities.py`（10 恒等式）、`/tmp/verify_terminal_blocks2.py`（ブロックカットオフ）、`/tmp/verify_code_bounds2.py`（界の向き）、`/tmp/verify_terminal_inequality.py`（含意チェーン）。いずれも `python3 <file>` で再実行可能。

---

### 日本語サマリー

**判定: 条件付きで妥当。** TERMINAL_GLOBAL.md は、k≥8 の attaining seller において、第一高枝が活性（`n(θ₁(1))>0`）という仮定の下で、前面ランクの順序仮定なしに終端等式 `Y_{m−1}=Y_m` を証明する。監査の結果、反例・符号誤り・界の向きの誤りは見つからなかった。

**確認した核心部分:**

1. **すべての variation（変分）:** (a) `b=f_m` を動かす質量変分では、条件付き法の固定により `P=q/(1−b)` と `U` が不変、`c_m=1−qx` のみが動き、`d'=1/[q(1−b)]−x` を導出確認。(b) `x=Y_m` を動かす top price 変分では `d` が速度 `b` で減少、`U` が速度 `−P` で減少することを確認。いずれも厳密ギャップ `Y_{m−1}>Y_m` が微小変分で保たれ、全高カットオフが固定されることを検証した。

2. **カットオフブロック（ホール・任意選択での等号含む）:** successive suffix records による分割を独立実装し、直接的な reserve スキャンと照合。証明のレジーム（全 `Yᵢ<1`）でブロック内全 rank の `θᵢ(1)=1−qY_l/F_{j−1}` が **101/101 一致**。カットオフが `[c_{j−1},c_j)` に属すること、ホール（`Y` の逆転）があってもブロック構造が成立すること、adverse tie の扱いが整合することを確認。`H≥log(1+Z/(1−x))` の導出（左矩形和が減少関数の積分を過大評価する方向）も正しい。

3. **正規化微分とスカラー証明:** 式 (1) の二つの形が `d'=1/[q(1−b)]−x` のもとで代数的に一致。(1) における `H` の係数 `1/(qx(1−b))−1>0`（`qx(1−b)<1` より）が非負であることが、コードが `H` の下界を両方の箇所に使える根拠であり、本文の主張どおり。`D(N+H)≤x(K−PN)` から (2) `N+(1−x+Z−bx)H≤Kx` への帰着（`D+xP≥1` を使用）の各ステップを代数的に検証。

4. **verify_terminal.py:** `PASS 6363` を再現。有理数分割・fail-loud 構造・全界の向き（H 下界、`1/q` 下界、N の二つの下界、D 下界、RHS 上界）を feasible なランダム点 98 件で数値確認し、すべて正しい方向。零除算ガード、feasibility ガード（`Z≥bx`、`b<1`、`x>0`）、初期箱 `Z∈[0,4]` の網羅性（`exp(4)/4>K+1` より）もすべて健全。

**留保:** (i) 式 (1) と微分評価の導出が依拠するツリー unfolding 恒等式（`∂T/∂d=−H`）は HAZARD_ROWS.md と同型で整合的だが、完全な再導出は未実施。(ii) `n(θ₁(1))=0`（非活性第一高枝）のケースは未解決のまま。(iii) 外部定理（THEOREM.md、ADJACENT.md、EXPOSURE.md、UNIFORM.md）は再証明していない。(iv) maximizer の任意選択に対する frozen certificate の頑健性は、本文の構成に依拠しており全選択についての同時検証はしていない。
