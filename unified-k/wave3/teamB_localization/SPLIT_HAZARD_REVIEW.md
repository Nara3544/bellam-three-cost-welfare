# SPLIT_HAZARD.md / verify_split_hazard.py 独立監査

対象: [SPLIT_HAZARD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_HAZARD.md)  
対象 SHA-256: `d6dffb2ce83deba8fa8b1d2ca4ba679b1ee23d926dc24822ed4eec443eef25db`  
対象: [verify_split_hazard.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_split_hazard.py)  
対象 SHA-256: `952c6d18f64b8fe5f22ed3ea4c6376e2ca559fc939a5385dcd0d6de90fb047a6`

照合先: [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md) (SHA-256: `6319ce01b727d7b57a580e704ed8b60f7ded5cecec5ff42d947bfe69d61791e4`)、[TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md) (SHA-256: `7272bbbabb7c02aa9791fbf808003fb9ed752b3cfae9cb896faa451b20552956`)、[TERMINAL_TWO.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_TWO.md)、[EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md)

## 判定

**条件付きで妥当。** 本文の記法恒等式・微分符号・ギャップ節点の実行可能性・カットオフ等式・adverse tie の扱いを独立に数値検証し、反例・符号誤り・界の向きの誤りは見つからなかった。`verify_split_hazard.py` は `PASS trees, bypasses, affine moves, boundary moves, gap moves: 180 145 145 64 81` を再現する。

留保: (i) 不等式 (1)(2) 自体はコードで直接検証されておらず、unfolding 論証に完全に依拠する；(ii) 記法 `v'` が速度か新値か曖昧；(iii) `d=M/q` の微分は左極限であり有限差分とは O(step) の誤差がある（本文は「left」明記で正しい）；(iv) コードのパラメータ範囲は限定されている（hazard∈[0.07,0.13]、Y パターン固定');

## 1. 記法の照合と基本恒等式

コードのパラメータ化（`verify_split_hazard.py` の `seller` 関数）において以下を確認した（ランダム 300 seller、すべて PASS）:

| # | 恒等式 | 結果 |
|---|--------|------|
| 1 | `Q = f[0]/f[j-1] = P_{j-1}` | 300/300 ✓ |
| 2 | `z_i = a_i · Y_i`（点質量 `f[i]−f[i−1]` 使用） | 1811/1811 ✓ |
| 3 | `z_j = b · y` | 300/300 ✓ |
| 4 | `Q ≥ q/(1−b)` | 300/300 ✓ |
| 5 | `U > c_{j−1}`（strict record より） | 300/300 ✓ |
| 6 | `U < c_j` | 300/300 ✓ |
| 7 | `y ≤ x`（`y=Y_j ≤ max_{i≥j} Y_i = x`） | 200/200 ✓ |

**注意:** コードのパラメータ化では `z_i = a_i·Y_i` であり、`Y_i` そのものではない。これは点質量 `f_i = F_i − F_{i−1}` と `Y_i = (1−c_i)F_i/q` から `z_i = f_i(1−c_i)/q = a_i·F_i·(1−c_i)/q = a_i·Y_i` と導かれる。本文の記法と整合的である。

## 2. 微分符号の監査（Signs）

本文の「Derivatives below are in the direction of increasing b, evaluated from the left」に従い、左微分を検証した:

| # | 主張 | 検証 | 結果 |
|---|------|------|------|
| 1 | `dz_j/db = y` | `z_j = b·y` より厳密に `dz_j/db = y`。有限差分でも厳密に一致 | 300/300 ✓ |
| 2 | `dd/db = C/(1−b) − y` | 左極限として正しい。有限差分は `1/(q(1−b+step)) − y` で O(step) 誤差 | 300/300 ✓ |
| 3 | `d(E(v)/q)/db = y`（moving node） | コードの `gain` 差分が厳密に `step·y` | 909/909 ✓ |
| 4 | `y(1−α) + (1−Q)yα + Qyα = y` | α 分解の和が `y` に一致 | 518/518 ✓ |
| 5 | `α = (1−v)/(Q(1−b)y) ≥ 0` | `v ≤ 1` より非負 | 518/518 ✓ |
| 6 | `1−v ≥ qx`（`v ≤ T=1−qx` より） | ツリー全節点で確認 | 518/518 ✓ |

**`dd/db` の有限差分について:** `d = 1/q − 1 − Z`、`Z = Σ a_i·Y_i`。`b` のみが変わるとき `q ∝ (1−b)`、`Z` は `z_j = b·y` のみが変化。有限差分 `(d_old−d_new)/step = 1/(q(1−b+step)) − y` であり、`step→0` で `C/(1−b) − y` に収束する。本文は「evaluated from the left」と明記しており、左微分として正しい。

## 3. ギャップ実行可能性の監査（Gap feasibility）

本文の主張: "All gap nodes strictly below c_j stay in (c_{j−1},c_j) for sufficiently small steps."

**検証結果（391 gap node、すべて PASS）:**

| # | 主張 | 結果 |
|---|------|------|
| 1 | ギャップ節点の新値 `tt = t − step·Q·y > c_{j−1}` | 391/391 ✓ |
| 2 | ギャップ節点の新値 `tt < c_j`（新コスト） | 391/391 ✓ |
| 3 | ギャップ節点の旧値 `t < c_j` | 391/391 ✓ |
| 4 | 親の変位 `(1−v)/(1−b) ≤ Q·y`（affine parent） | 518/518 ✓ |
| 5 | カットオフ実行可能性 `tt ≤ cutoff(cc,ff,vv,i)` | 10718/10718 ✓ |

**親の変位 ≤ Q·y の導出:** affine parent `v ≥ c_j` について `1−v ≤ 1−c_j = Q(1−b)y`（`c_j = 1−P[j]·y = 1−Q(1−b)y` より）。したがって `(1−v)/(1−b) ≤ Qy`。ギャップ節点は速度 `Qy` で下降し、親はそれ以下の速度で下降するので、親子間のギャップは保たれる。✓

**「bidding the reserve there must weakly beat the best tail bid, by a left limit」の評価:** この論証はスケッチ的である。コードは `tt ≤ cutoff(cc,ff,vv,i)` を厳密有理数で検証しており（10718/10718 PASS）、数値的根拠は強い。ただし解析的導出の詳細は本文では十分に展開されていない。

## 4. タイの扱いの監査（Ties）

**Adverse ties の規約:** コードの `cutoff` 関数は条件 `(v−c[l])*f[l] >= profit`（弱不等式）を使用する。これは同利潤時に**低い bid**（低い rank）が勝つことを意味し、EXPOSURE.md の "adverse ties"（売り手に不利なタイ断定）と整合する。

**検証結果:**

| # | 主張 | 結果 |
|---|------|------|
| 1 | 同利潤時に低い bid が `cutoff` に含まれる（`>=` が `>` でない） | 697/697 ✓ |
| 2 | reserve `c_r` で bid `c_r` が全 later bid を支配: `(1−c_r)F_r ≥ (1−c_l)F_l` for `l > r` | 177/177 ✓ |
| 3 | root で ranks `j..r` のカットオフが厳密に `U` に等しい | 831/831 ✓ |
| 4 | later cutoffs（`i > r`）が `≥ c_r` | 275/275 ✓ |
| 5 | 全 tail cutoffs（`i ≥ j`）が `≥ U` | 1106/1106 ✓ |
| 6 | 前後でコスト順序が不変（positive gain status 不変） | 11018/11018 ✓ |

**`c_r` の支配性の導出:** `(1−c_r)F_r = q·Y_r = q·x`、`(1−c_l)F_l = q·Y_l ≤ q·x`（`l > r` では `Y_l ≤ x`）。adverse ties の下で `c_r` の bid がタイにも勝つ。✓

**「a cutoff equal to c_j for a rank missed only from the left is impossible」の評価:** この論証は微妙である。adverse ties（低 bid 優先）の下で、より高い bid が `c_j` で勝つなら其の利潤は `c_j` の利潤を厳密に超える。連続性により `c_j` の左極限でも厳密に超えるため、カットオフがちょうど `c_j` で「左からのみ miss」という状況は生じない。コードの boundary moves（`t == c[j]`）は 64 件あり、すべて feasibility を満たす。ただしこのケースの解析的処理の詳細は本文では簡潔すぎる。

## 5. 不等式 (1)(2) の界の向き

本文の不等式:
```
(1) C(1+H)/[(1−b)y] ≤ H + N + L W,  L = (K − qN/(1−b))₊
(2) W ≤ min((B−B₀)/D, H − B₀/D − log(1+t/(1−x)))
```

**ローカルソース界 `y[K−Qα n(v)] ≤ yL` の検証:**
- `Qα = (1−v)/((1−b)y)`
- `v ≤ T = 1−qx` より `1−v ≥ qx`（518/518 ✓）
- `n(v) ≥ N`（envelope 単調性、`v ≥ U`）
- `y ≤ x` より `x/y ≥ 1`
- したがって `Qα·n(v) = (1−v)n(v)/((1−b)y) ≥ qx·N/((1−b)y) ≥ qN/(1−b)`
- `K − Qα·n(v) ≤ K − qN/(1−b)`、右辺が負なら `L=0` で界は自明、非負なら `L` そのもの。✓

**ギャップ節点のソース界 `y[K−Q n(v)] ≤ yL`:** `Q ≥ q/(1−b)`（300/300 ✓）と `n(v) ≥ N` より `Q·n(v) ≥ qN/(1−b)`。同上の論法で `K−Q·n(v) ≤ L`。✓

**(2) の flows:** `B−B₀ ≥ 0`（200/200 ✓）、`D = 1−x+t > 0`（200/200 ✓）、`B₀/D > 0`（200/200 ✓）。直接 prefix children の重み下界 `log(1+t/(1−x))` は TERMINAL_GLOBAL の左矩形評価と同じもので、`t/(1−x) > 0`（200/200 ✓）。

**注意:** 不等式 (1)(2) 自体を直接検証するコードは存在しない。これらは unfolding 論証からの解析的帰結であり、`verify_split_hazard.py` は feasible motion（カットオフ実行可能性と gain 微分）のみを検証する。

## 6. verify_split_hazard.py の監査

`python3 -B verify_split_hazard.py` を実行し **`PASS trees, bypasses, affine moves, boundary moves, gap moves: 180 145 145 64 81` を再現** ✓

**コードの構造:**
- 180 個のランダム seller（`m∈[4,7]`、`j∈[2,m)`、hazard∈[0.07,0.13]）
- `step = min(a[j]/2, 10⁻⁷)` で `b = a[j]` を減少
- ツリーをスタックで探索し、各節点で:
  - コスト順序の不変性を assert
  - moving node で gain 微分が厳密に `step·y` を assert
  - root で ranks `j..r` のカットオフが `U` に等しいことを assert
  - 全 tail cutoff が `≥ U` を assert
  - 移動後のカットオフ `tt ≤ cutoff(cc,ff,vv,i)`（実行可能性）を assert
- カウンタで全ケース（bypass, affine, boundary, gap）が網羅されることを assert

**コードの限界:**
1. **パラメータ範囲が限定:** hazard∈[0.07,0.13]、`Y=[1, 0.8,…,0.8, ~0.66–0.70, …, 0.70]` の固定パターン。一般の seller をカバーしない。
2. **微小ステップのみ:** `step ≤ 10⁻⁷` で無限小運動のみテスト。有限運動は未検証。
3. **不等式 (1)(2) は未検証:** feasible motion のみで、最終的なスカラー不等式はコードの対象外。
4. **`cutoff` 関数の解釈:** コメント "Last reserve from which a price of acceptance below f[i] can match the best bid covering i" の「reserve」の意味が標準的なオークション用語とやや異なる。コードは自己整合的で全 assert を通過するが、関数の意味論的正しさは本文のフレームワークに依拠する。

## 7. TAIL_MOTION / TERMINAL_GLOBAL との整合性

| 項目 | TAIL_MOTION | SPLIT_HAZARD | 整合性 |
|------|------------|-------------|--------|
| split の選択 | last strict split `j` | Same | ✓ |
| `U = 1−Qx > c_{j−1}` | 使用 | 使用 | ✓ |
| affine map | `p ↦ 1−(1+ε)(1−p)` | `p ↦ 1−(1−p)(1−b_new)/(1−b)` | ✓（同型） |
| prefix dominance | `c_{j−1}` beats tail bids | Same | ✓ |
| H 下界 | `log(1+Z/(1−x))` | `log(1+t/(1−x))`（prefix のみ） | ✓（部分和） |
| unfolding | TERMINAL_GLOBAL の規約 | Same | ✓ |
| adverse ties | 最小 acceptance 優先 | Same（`>=` in code） | ✓ |

**TERMINAL_TWO との関係:** 本文は「This extends the first-hazard decrease of TERMINAL_TWO to a suffix of arbitrary length.」と主張。TERMINAL_TWO は `b = a_m`（top hazard）を両方向に動かすのに対し、SPLIT_HAZARD は `b = a_j`（split point の hazard）を減少方向のみに動かす。拡張の方向性は整合的である。

## 8. 所見と異議（Findings and Objections）

### 所見（Findings）

1. **微分符号はすべて正しい。** `dz_j/db = y`、`dd/db = C/(1−b) − y`（左極限）、`d(E(v)/q)/db = y` を独立に検証し、すべて一致した。

2. **ギャップ実行可能性は数値的に頑健。** 391 のギャップ節点すべてが `(c_{j−1}, c_j)` に留まり、親の変位 `≤ Qy` も 518/518 で確認。カットオフ実行可能性は 10718/10718。

3. **Adverse ties の扱いは一貫。** コードの弱不等式 `>=` が低 bid 優先を正しく実装し、EXPOSURE.md の規約と整合する。

4. **`Q ≥ q/(1−b)` がギャップ節点のソース界に本質的。** この不等式（300/300 で確認）が `K−Q·n(v) ≤ L` の導出に使われており、正しい。

### 異議・留保（Objections and Reservations）

1. **記法 `v'` の曖昧性:** "v'=(1−v)/(1−b) if v≥c_j, v'=Qy if U≤v<c_j" の `v'` は速度（step に関する微分係数）であり、新値ではない。新値は `v − step·v'`。この記法は誤解を招きやすい。"These are linear motions" という記述と合わせて読めば意図は明確だが、記号の定義を明示すべきである。

2. **不等式 (1)(2) はコードで未検証:** `verify_split_hazard.py` は feasible motion のみをテストし、最終的なスカラー不等式 (1)(2) は検証しない。これらは unfolding 論証に完全に依拠しており、TAIL_REVIEW や TERMINAL_REVIEW で指摘されたのと同様に、unfolding 恒等式の完全な再導出は本レビューでも行っていない。

3. **ギャップ節点の解析的実行可能性論証がスケッチ的:** "For a gap child, bidding the reserve there must weakly beat the best tail bid, by a left limit. The best tail profit at the parent scales with the affine factor, exactly as F_{j−1} does." — この論証の詳細は展開されておらず、コードの数値検証（10718/10718 PASS）に依拠する部分が大きい。

4. **`c_j` でのタイの論証が簡潔すぎる:** "If a higher bid wins at c_j, its profit strictly exceeds the profit at c_j (adverse ties), hence also the left limit of posting there, so a cutoff equal to c_j for a rank missed only from the left is impossible." — "higher bid wins at c_j" の意味（reserve `c_j` では `c_j` 超の bid は infeasible である点）を含め、より精密な記述が望ましい。

5. **コードのパラメータ範囲が限定:** hazard∈[0.07,0.13]、固定 Y パターンのみ。より広範なパラメータでの検証が望ましい。

6. **`d=M/q` の `M` が明示的に定義されていない:** TERMINAL_GLOBAL では `d = 1/q − 1 − Z` だが、SPLIT_HAZARD では `d=M/q` とのみ書かれ `M` の定義がない。文脈から `M = 1 − q − qZ` と推測されるが、明示すべきである。

## 再現方法

```
cd …/unified-k/wave3/teamB_localization
python3 -B verify_split_hazard.py        # PASS …: 180 145 145 64 81 を確認
```

独立チェッカー（セッション scratch の /tmp、repo 外）:
- `/tmp/verify_split_hazard_v2.py`（記法恒等式・微分符号・ギャップ実行可能性・カットオフ等式、300 seller）
- `/tmp/verify_ties_bounds.py`（タイ断定・界の向き・フロー保存、200 seller）
- `/tmp/debug_split_hazard.py`（`z_i = a_i·Y_i` の確認と `dd/db` 有限差分の検証）

---

### 日本語サマリー

**判定: 条件付きで妥当。** SPLIT_HAZARD.md は TAIL_MOTION の last strict split において、TERMINAL_TWO の first-hazard decrease を任意長の suffix に拡張する。監査の結果、反例・符号誤り・界の向きの誤りは見つからなかった。

**確認した核心部分:**

1. **微分符号（Signs）:** `dz_j/db = y`（厳密）、`dd/db = C/(1−b) − y`（左極限）、`d(E(v)/q)/db = y`（909/909）、α 分解 `y(1−α)+(1−Q)yα+Qyα = y`（518/518）— すべて独立に検証して一致。

2. **ギャップ実行可能性（Gap feasibility）:** 391 のギャップ節点がすべて `(c_{j−1}, c_j)` に留まる。親の変位 `(1−v)/(1−b) ≤ Qy`（518/518）がギャップ保持の鍵。カットオフ実行可能性 10718/10718。

3. **タイ（Ties）:** コードの弱不等式 `>=` が adverse ties（低 bid 優先）を正しく実装。root で ranks `j..r` のカットオフが厳密に `U`（831/831）、later cutoffs `≥ c_r`（275/275）、`c_r` が全 later bid を支配（177/177）。

4. **界の向き:** `Q ≥ q/(1−b)`（300/300）、`v ≤ T=1−qx`（10718/10718）、`1−v ≥ qx`（518/518）、ローカルソース界 `K−Qα·n(v) ≤ L` の導出チェーン — すべて正しい方向。

**異議・留保:** (i) 記法 `v'` が速度か新値か曖昧；(ii) 不等式 (1)(2) はコードで直接検証されず unfolding 論証に依拠；(iii) ギャップ節点と `c_j` タイの解析的論証がスケッチ的；(iv) コードのパラメータ範囲が限定（hazard∈[0.07,0.13]、固定 Y パターン）；(v) `d=M/q` の `M` が明示的に定義されていない；(vi) unfolding 恒等式の完全な再導出は未実施（TAIL_REVIEW/TERMINAL_REVIEW と同様）。
