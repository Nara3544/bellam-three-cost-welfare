# TERMINAL_TWO.md / verify_terminal_two.cpp / STRONG_EXPOSURE.md / verify_strong_exposure.py 独立監査（三者審査）

対象: [TERMINAL_TWO.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_TWO.md)  
対象 SHA-256: `88ec800a471d20f406ad1ae5896383049377d39dffdf1e3faebbe23ef2404891`  
対象: [verify_terminal_two.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_terminal_two.cpp)  
対象 SHA-256: `197a320c19f0d470ac5239d8b1ff428a3db1d061860bffb4ff9d9a7c7105366b`  
対象: [STRONG_EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/STRONG_EXPOSURE.md)  
対象 SHA-256: `716b31846e7e8516f5514ccf85f07a3faf08df8cab6738f716241adcb23e37ed`  
対象: [verify_strong_exposure.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_strong_exposure.py)  
対象 SHA-256: `c46660523aaf76ff719c4824c0e2d8d93f37a69b0e6253f32c1826a347432696`

照合先: [TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md)、[EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md)、[HOLE_VARIATION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HOLE_VARIATION.md)、[HYBRID_BOX.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HYBRID_BOX.md)、[TERMINAL_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_REVIEW.md)、[EXPOSURE_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE_REVIEW.md)、[finite-support/THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) (B)–(F)、[continuous/ADJACENT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/ADJACENT.md) §2、[continuous/SUPPORT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/SUPPORT.md) §3、[unified-k/prover/PREFIX_REDUCTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/PREFIX_REDUCTION.md) §0

## 判定

**条件付きで妥当。最終問「full activation の下で最後の3ランクが等しいと結論できるか」への答えは YES（下面の連鎖と留保付き）。** 4ファイルのすべての境界・不等式を独立に検証し、反例・符号誤り・界の向きの誤りは見つからなかった。`verify_terminal_two.cpp` は `PASS 836585`、`verify_strong_exposure.py` は `PASS 29948` をいずれも再現した。数値補助検査（任意 seller 上、証明の代替ではない）もすべて合格した。

結論の連鎖（k≥8、canonical one-high buyer、高値 1 正規化、`Y_i=(1−c_i)F_i/q`）:

1. [TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md): `n(θ_1(1))>0`（full activation なら従う）の下で `Y_{m−1}=Y_m=x`。
2. TERMINAL_TWO: full activation の下で `Y_{m−2}>x` は矛盾 → `Y_{m−2}≤x`。
3. STRONG_EXPOSURE の Terminal implication: `Y_{m−1}=Y_m` のもとで j=m−2 の bypass（⟺ `Y_{m−2}<x`）は矛盾 → `Y_{m−2}≥x`。この部分は本文の主張どおり k≥4 で full activation 不要。
4. 三場合は網羅的ゆえ `Y_{m−2}=Y_{m−1}=Y_m`、すなわち最後の3正ランクの高値 bid 利得 `(1−c_i)F_i=qY_i` が等しい。

留保は §6 にまとめる（最大のものは frozen certificate の unfolding 機構への依存と、「full high activation」の本文内定義の欠如）。

## 1. TERMINAL_TWO.md の記法・恒等式の照合

本文の記法を EXPOSURE.md / PREFIX_REDUCTION.md §0 と突き合わせた。`a=a_j=f_j/F_j`、`b=a_m=f_m`（`F_m=1`）はハザード、`Q=P_{j−1}=q/F_{j−1}`、`z_i=f_i(1−c_i)/q=a_iY_i`。以下を解析的に導出確認し、ランダム seller で数値確認した（§5）：

| # | 主張 | 検証 |
|---|------|------|
| 1 | `Q=Π_{0<i<j}(1−a_i)` | ✓ |
| 2 | 厳密恒等式 `Q(1−a)(1−b)=q`（ゆえに `1/q=1/(Q(1−a)(1−b))`） | ✓ |
| 3 | `z_j=ax`, `z_m=bx`, `Z=t+(a+b)x=Σ_{i>0}z_i` | ✓ |
| 4 | `d=M/q=1/q−1−Z`（`qZ=1−q−M` より） | ✓ |
| 5 | `D=1−x+t=E(U)/q`, `E=D+ax=E(V)/q`（`U∈(c_{j−1},c_j)`, `V=c_j` のとき） | ✓ |

## 2. TERMINAL_TWO.md の各境界・不等式の監査

**(a) `Q≥(1−t/x)₊`「by the preceding high contact」— 証明を再構成、正しい。** 機構は次のとおり。preceding high contact `Y_{m−2}>x` は `U=1−Qx>c_{j−1}` と同値（`Qx<1−c_{m−2} ⟺ qx<(1−c_{m−2})F_{m−2}=qY_{m−2}`）で、`U<c_j` は `a>0` から常に成り立つ。`U∈(c_{j−1},c_j)` では `D=E(U)/q` が成り立ち、`E(U)≥f_0U=qU`（rank-0 項）ゆえ `D≥U`、これは `Q≥1−t/x` と同値。正部の扱いも自明。数値確認: 仮定を満たす tied seller 63022 件で違反 0（最小マージン 2.1e-05）、別実行 43944 件でも違反 0・`D−U` 最小 2.0e-04。一方、仮定を外した tied seller（`Y_{m−2}≤x`）では 17197 件中 8046 件で破れ、ランダム seller でも破れる — 「preceding high contact が本質的」という帰属は正確である。

**(b) `1/q≥exp(t)/[(1−a)(1−b)]` — 正しい。** 恒等式 2 より `1/Q≥exp(t)` を示せばよい。`Q=Π(1−a_i)≤exp(−Σa_i)≤exp(−t)`（`Y_i≤1` より `z_i=a_iY_i≤a_i`；`Y_i<1` は `n(θ_1(1))>0` から TERMINAL_GLOBAL と同様に導かれる）。また `1/q≥exp(Z)` も従う（`1/(1−a)≥e^a`, `1/(1−b)≥e^b`, `x≤1`）。

**(c) 二つの高カットオフ `U=1−Qx>c_{j−1}`, `V=c_j=1−Q(1−a)x` — 正しい。** `V=c_j` は `Q(1−a)=P_j` と `P_jx=1−c_j`（`Y_j=x`）から厳密に一致。**境界注意:** tied の下ではトップカットオフ `θ_m(1)` がちょうどペナルティランクコスト `c_{m−1}` 上に乗る（`θ_m(1)=1−(1−c_m)/F_{m−1}=c_{m−1}`）。本文は「V approached from the left」で missed mass `F_{j−1}` を扱っており、この境界点の扱いは整合する。`U>c_{j−1}` の厳密性は `Y_{m−2}>x` の厳密性と同値。

**(d) `n≤N≤K+1` — 正しい。** `U<V`（`a>0`）と `n_K` の単調性から `n≤N`。`N≤K+1=1/λ` は attaining pair で canonical test (D) が pass すること（`N_K(c_m)≤1`）から。

**(e) `H≥log(1+t/(1−x))+ax/D+bx/E` — 矩形論法として整合、機構依存は留保。** TERMINAL_GLOBAL のレビュー済み粗い界 `H≥log(1+Z/(1−x))` を、最後の2ブロックを矩形のまま残す形に精密化したもの。減少関数 `1/(1−x+s)` の左矩形和は積分を過大評価するので `log(1+t/(1−x))+ax/D+bx/E ≥ log(1+Z/(1−x))` は数値的にも確認（違反 0）。`H` 自身が frozen certificate の重み和である点は TERMINAL_REVIEW と同じ留保（§6）。

**(f) `1/q≤(t+ax)n+bxN≤ZN` — 証明を再構成、正しい。** high equality `Σf_i(1−c_i)n_K(θ_i(1))=1` を q で割ると `1/q=Σz_in_K(θ_i(1))`。nested cutoffs `θ_i(1)≤θ_j(1)=U`（i<j）と単調性から各項 `≤n`、`θ_m(1)=V` 項は `N`。ゆえに `1/q≤tn+axn+bxN`、さらに `n≤N` で `≤ZN`。

**(g) "Full activation implies `1/q−1−Z<K(1−x)`" — 正しい（実は rank-1 の活性だけで十分）。** PREFIX_REDUCTION §0 より `(0,c_1]` 上 `n_K(u)=(K−M/(qu))⁺`、活性閾値 `ℓ_C=M/(qK)`。rank 1 が活性なら `θ_1(1)>ℓ_C`。また直接の reserve 掃引から `θ_1(1)=max(0,min(c_1,1−Y_max))≤1−Y_max≤1−x`（`Y_max≥Y_{m−1}=x`、m≥2）。ゆえに `M/q<Kθ_1(1)≤K(1−x)`、すなわち `1/q−1−Z<K(1−x)`。なお「full high activation」は両本文とも局所定義がなく、自然な読みは「全正ランクが H=1 で厳密活性（`n_K(θ_i(1))>0`、同値に `θ_i(1)>ℓ_C`）」（[UNIFIED_STATUS_AND_IMPOSSIBILITY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/UNIFIED_STATUS_AND_IMPOSSIBILITY.md) の "strict activation of all positive costs at H=1" と整合）。この不等式には rank-1 活性だけで十分で、TERMINAL_GLOBAL の仮定 `n(θ_1(1))>0` が既にそれを与える — 仮定は十分（やや過剰）である。

**(h) `Z<4` — 正しい。** `N≥1/(qZ)≥exp(Z)/Z`（(b),(f) より）、`N≤K+1≤111/20=5.55<exp(4)/4≈13.65`、`exp(Z)/Z` は `Z≥1` で増加 → `Z<4`。初期箱 `t∈[0,4]` は `t≤Z<4` を覆う。

**(i) 低ノードとエッジ — 正しい。** tied の下 `b=θ_m(1)=V=c_j` ゆえ全低値 `≤c_j`（ADJACENT §2），`c_j` より厳密に上の低ノードは不存在。ノード値 `v≤c_j` で正の gain を持つエッジの rank i は `c_i<v≤c_j` より `i<j`。

**(j)スロープ上界 `p₁=x(K−Qn)₊/D`, `p₂=x(K−QN)₊/E` — TERMINAL_GLOBAL の frozen derivative 式との整合を確認。**TERMINAL_GLOBAL の式は子値 v に関する frozen score の微分 `≤[K·F_below−qN]/E(cutoff)`（`F_below` はカットオフ直下の質量）。ここで `U` 直下も `V=c_j` の左側も質量 `F_{j−1}`（本文の主張どおり）で `F_{j−1}/q=1/Q` より、微分 `≤[K/Q−n]/D`（rank-j 子）および `≤[K/Q−N]/E`（rank-m 子）。これに `xQ` を掛けると恰も `p₁`, `p₂`（正部は `K−Qn<0` のときも上界として有効）。TERMINAL_REVIEW が検証した代数ステップ `Σf_in(θ_i)≤N·Σf_i` の移植も符号を含め一致。

**(k) 変分の速度 — すべて導出確認。** (i) b 変分（TERMINAL_GLOBAL と同一）: `N=1+(1+H)(C/(1−b)−1)` は `N=(1+H)/(qx(1−b))−H` と代数的に一致 ✓。(ii) a 変分（b,x 固定、c_j 未満の条件付き法固定）: `q=Q(1−a)(1−b)`（恒等式 2）、`F_{j−1}=(1−a)(1−b)` より `Q` 不変 → `U` 不変、`dV/da=Qx` ✓；`t` は不変（`z_i` は分子・分母とも `F_{j−1}` でスケール）ゆえ `dd/da=d(1/q)/da−dZ/da=1/(q(1−a))−x` ✓。(iii) x 変分（ハザード固定、tie を保って `Y_{m−1}=Y_m=x` を増加）: `dU/dx=−Q`, `dV/dx=−Q(1−a)` ✓；`dM/dx=−f_{m−1}P_{m−1}−f_mq=−q(a+b)` より `dd/dx=−(a+b)` ✓。

**(l) 不等式 (1) `a(n+H−p₁)+b(N+H−(1−a)p₂)≤0` — 構造は整合、導出は frozen 機構に依存（留保）。** 係数 `a,b` は辺重み `z_j/x`, `z_m/x`、`−ap₁`, `−b(1−a)p₂` はそれぞれ速度 `−Q`, `−Q(1−a)` と (j) の微分上界の積（`ax·(−Q)·p₁/(xQ)=−ap₁` 等）と一致し、`(a+b)H` は `d` の速度 `−(a+b)` と unfolding の `−Hδ'` から来る項と整合する。完全な再導出は §6 の留保。

**(m) 変分中で earlier high cutoff が動かないこと — 機構を確認。** a 変分では全利潤が一様に `(1−a)` 倍される（`q` と `c_j` 未満の質量が同じ率でスケール、`c_j` bid 利潤 `qx` も同様）ため最適 bid と missed set は不変。x 変分では `qY_{m−2}>qx` の厳密ギャップが微小増加で持続するため `R≤c_{j−1}` での最適 bid は rank ≤ j−1 のみで決まる。いずれも「十分小さな変分」で有効。

## 3. verify_terminal_two.cpp の監査

**実行:** 記事第一行どおり `clang++ -std=c++17 -O3 -ffp-contract=off verify_terminal_two.cpp && ./a.out` を実行し **`PASS 836585` を再現**（本文の観測値と完全一致）。

**プロトコル:** HYBRID_BOX の interval protocol と一致 — 各演算を `2⁻⁵¹|x|+2⁻¹⁰⁰⁰` で外向き丸め、分母非正で `abort`（fail-loud）、dyadic 二分、幅カットオフ `1e-6`（x 次元は重み 4）、停止は `exit(1)`。`exp1` は次数 10 の Taylor（Horner）で `t≥0` では `exp` の下界 ✓。`logR(a,r)` は `log(1+a/r)` を界する（`logBound(a.l/r.h)−1e-10` が下界、`logBound(a.h/r.l)+1e-10` が上界 — 単調性の向きも確認）✓。

**各界の向き（すべて Valid と判定）:**
- `inv=(exp1(t.l)/(1−a.l)/(1−b.l)).l ≤ 1/q` ✓（(b) の界を下端点で評価）。
- 棄却 3 本はそれぞれ `1/q≤(K+1)Z`、`1/q<1+Z+K(1−x)`（全活性）、`1/q≤(K+1)x(1−b)` に対応。最後のものは `N≤K+1` と stationarity 等式 `N=1+(1+H)(C/(1−b)−1)` から `C≥1−b` なら `N≥C/(1−b)`、`C<1−b` なら `1/q=Cx<(1−b)x` の場合分けで導かれる ✓（`H≥0`）。
- ガード `Z.l≤0 / x.l==0 / x.h≥1 / a.h≥1 / b.h≥1` はすべて「分割して続行」（保守的）で音声 ✓。`a.l≥1∨b.l≥1∨x.h≤0` の棄却は仮定違反箱の除外として正当 ✓。
- `Q=pos(1−t/x).l` は (a) より真の `Q` の下界 ✓。`H`, `C=(inv/x).l` は下界 ✓。
- `N=max((inv/Z).l,(1+(1+H)(C/(1−b)−1)).l)`: 第二項は `H,C` について単調増加（`C/(1−b)>1` が `qx(1−b)<1` から常に成り立つ）なので下界代入は有効。ただしコードの下界 `C_code` が `C_code/(1−b)<1` となる箱では単調性が反転する — この場合も式値 `≤1≤N_true`（`N_true≥C_true/(1−b)>1`）となることを場合分けで確認し、界は有効 ✓。`n` の界も同型の場合分け（`−b·p` に上界 `p` を使う向きも含め）で有効 ✓。
- `p=(x·pos(k−Q·N)/E).h` は `p₂` の上界 ✓（`Q,N` 下界・`k≥K` で分子が大きくなり、`E` 区間は真値を含む）。`slope=min(1,ratio.l)` は `s≤min(1,r(C_true))` を満たす ✓（`b≥a` で `r` は `C` 増加、`b<a` で `r>1` — いずれも導出確認、`dr/dC` の符号は `b−a`）。
- `n0=1+slope(N−1)−bp` と gap 補正 `n≥n0+s·gap₊/(bx+s(t+ax))` は本文の代数と一致し、`N_true>1`（`N≥C/(1−b)>1`）を使う向きも含め有効 ✓。
- 最终判定 `(J.l>0&&L.l>0)||(aJ+bL).l>0` は (1) の厳密正性を証明して箱を除外。`J.l>0∧L.l>0` だけでの除外も、feasible 点では `a,b>0`（正質量）ゆえ `aJ+bL>0` となり音声 ✓。

**logR の定義域（本文の `1−x≥10⁻⁶/8`, `|k|≤26`）:** 計測用に計装したバイナリで実行したところ、`logR` 呼び出し 809416 回のうち分母下端 `1−x.h` の最小は **`2⁻¹⁰≈9.77e-4`**（主張値 `1.25e-7` より遥かに大きく）、`frexp` の `|k|` 最大は **7**（主張 26 以下）、分母非正は一度もなし。ゆえに `1e-10` のパディングは実際の実行で十分すぎるほど有効であり、PASS は音声である。

** Minor notes（音声性に影響しない）:** (i) gap 補正の除算分母 `bx+s(t+ax)` と slope 比の分母 `C/(1−b)−1` の正性は、上記の経験的マージン（`1−x.h≥2⁻¹⁰`）に支えられており、本文はこれを証明していない（実際の実行では abort なし・決定論的ゆえ PASS は成立）。(ii) 初期箱 `[0,4]×[0,1]³` の網羅性は `t≤Z<4`, `x,a,b∈(0,1)` から ✓。

## 4. STRONG_EXPOSURE.md の監査

**主定理（不等式 (1)）の証明を行単位で検証 — 正しい。** 摂動 `c'=c+η<w`, `F'=F(u−c)/(u−c')`, `ε=Fη/(u−c')`（rank j+1 から rank j へ質量 ε を移しつつ rank-j bid 利潤 `(u−c')F'` を `(u−c)F` に保つ）の代数をすべて再導出：平均減少 `Bη+ε(d−u)>0`（`B>0`, `d≥u`）、rank-j bid 利潤変化がちょうど `ε(v−u)`、rank-j gain 変化 `Bη+ε(v−u)`（`v=w` で `η` に対する比が `F[(w−c)/(u−c)−a]>0` — 仮定 `w−c>a(u−c)` がまさに正値性を保証）、first best の変化 `−ε(d−v)`（`w≤v≤u`）、`v>d` で `ΔW=0`。reserve ごとの cases（`v≤c`；`w≤v≤u` で `R<c` / `c≤R<v` / `R≥v`；`v>d` で `R<c` / `c≤R<d` / `R≥d`）をすべて追跡し、loss が全 reserve で弱く増加することを確認した。特に `c≤R<d`, `v>d` で「old bid が両 rank を coverする」ステップは `v>V`（argmin `l*`）から bid `c_{l*}` が `[R,d)` の全 bid を厳密に支配することにより正当化される。また `v>d` の strict domination の小 η での持続（有限性）も明示されている。矛盾の向き（全 reserve で loss 弱増・first best 厳減 → 比が `λ` を超え γ_k の最小性に矛盾）は EXPOSURE.md と同じパターンで正しい。`v≤c` の supported buyer が存在する理由（さもなくば SUPPORT §3 の collapse が ADJACENT の厳密減少に矛盾）も EXPOSURE_REVIEW 済みの論法と一致。

**境界の扱い:** `η` には `c'<w`, `c'<d`, 両隣接質量正、strict gap の持続がまとめて課される必要があるが「sufficiently small η」で充足可能（EXPOSURE_REVIEW と同じ編集上の注記で、反例ではない）。

**Terminal implication — 正しい。** tied `Y_{m−1}=Y_m` の下で `b=θ_m(1)=c_{m−1}` が厳密に成り立つこと（§2(c)）が出発点。j=m−2 bypass なら `Y_j<Y_{m−1}` かつ rank m−1 は（弱い）high contact ゆえ `θ_{m−1}(1)≤c_j`（`[c_j,c_{m−1})` の全 bid が高値で `c_{m−1}` に厳密に負ける）、nested cutoffs より rank ≤ m−1 の枝はすべて `≤c_j` で、露出可能なのは rank-m 枝のみ（EXPOSURE の penultimate hole）。その選ばれた子 `u≤min(b,V_j)≤c_{m−1}`、子孫は `≤c_j`（`u≤c_{m−1}` で正 gain を持つ rank は `≤j` で、その閾値 `T_i(u)≤c_i≤c_j`）。ゆえに `(c_j,c_{m−1}]` の supported value は高々 `{u}` の一個で、`(c_{m−1},V_j]` には存在しない（低値 `≤b=c_{m−1}`、高値 1 は bypass より `>V_j`）。主定理より `w=u` として `u−c_j≤a(u−c_j)`、`a=f_j/F_j∈(0,1)` ゆえ `u≤c_j` で矛盾。エッジケース `u≤c_j` も（露出値が全く存在しないことになり EXPOSURE の主定理に直接矛盾）排除される。本文の主張どおりこの部分は **k≥4（m≥3）で `Y_{m−1}=Y_m` さえあれば full activation 不要** である。

## 5. verify_strong_exposure.py の監査と数値補助検査

**実行:** `python3 -B verify_strong_exposure.py` → **`PASS 29948` を再現**（本文と一致）。

**コード照合:** `verify_redistribution` からの import は `Fraction` ベースの厳密有理数演算 ✓。`bid` は利潤最大・同点時最小価格＝最小受理確率（adverse rule と整合）✓。摂動 `eta=(u−c_j)/128`, `eps=F·eta/(u−c_j−eta)` は本文の `c'`, `ε` と一致 ✓。フィルタは本文の case 仮定と対応する：`v≤c_j` は無条件で検査（bullet 1）、`v∈(c_j,d]` は `v∈(c',u]` かつ新 rank-j gain ≥ 旧（＝本文の正値条件 `Bη+ε(v−u)≥0` と同値）ときのみ、`v>d` は新 rank-j bid を厳密に支配する higher bid が存在するときのみ（strict domination の持続）✓。reserve 点は両 seller のコスト・`v`・tie reserve `r=v−(v−p_l)H_l/H_i`・隣接中点（interior）を含み、第一 best の弱減少と loss の弱増加を assert ✓。カバレッジは n=3..5 コスト・3 種の質量パターン・`j∈[1,n−2]`・`u∈{d, midpoint}` の回帰であり、本文も「regression であって証明ではない」と明記している ✓。

**数値補助検査（任意 seller 上、証明の代替ではない）:** scratch 親ディレクトリの `audit_final.py` / `audit_qclaim.py` / `audit_mech.py`（repo 外）。TERMINAL_TWO の仮定を満たす tied seller を構成（`c_m=1−(1−c_{m−1})F_{m−1}` で tie を厳密に作る）し、§1–2 の全代数主張を検査：**43944 件で違反 0**（`Q(1−a)(1−b)=q`, `Q≥(1−t/x)₊` 最小マージン 3.6e-05, `D≥U` 最小 2.0e-04, `U∈(c_{j−1},c_j)`, `V=c_j`, `D=E(U)/q`, `E=E(V)/q`, `z_j=ax`, `z_m=bx`, `M/q=1/q−1−Z` など）。`Y_i<1` の regime 内 464 件でも違反 0（`1/q≥exp(t)/((1−a)(1−b))`, `1/q≥exp(Z)`, 矩形≥積分 を含む）。仮定を外すと `Q≥(1−t/x)₊` は破れる（tied だが `Y_{m−2}≤x`: 17197 件中 8046 件で violation）— (a) の帰属の正しさを裏付ける。

## 6. 留保

1. **Frozen certificate の unfolding 機構:** TERMINAL_TWO の stationarity 等式（b 変分の `N` 式、a 変分の左微分上界）と不等式 (1)、およびスロープ上界 `p₁,p₂` の導出は、TERMINAL_GLOBAL の frozen derivative 式とツリー unfolding（`−Hδ'`）に依拠する。代数的整合性・速度・界の向き・コード実装はすべて検証したが、unfolding 自体の完全な再導出は本レビューでも行っていない（[TERMINAL_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_REVIEW.md) の留保 1 と同じ）。
2. **「full high activation」の定義欠如:** 両本文とも局所定義がない。自然な読み（全正ランクが H=1 で厳密活性 `n_K(θ_i(1))>0`）の下では使用される帰結はすべて検証済みで、かつ (g) の不等式は rank-1 活性だけで十分である。読者がより弱い意味に解した場合、TERMINAL_TWO の適用範囲は変わりうる — 定義の明記を推奨する。
3. **外部依存:** TERMINAL_GLOBAL（`n(θ_1(1))>0` と k≥8 が必要、`K≤91/20` は k=8 witness 由来）、EXPOSURE.md、HOLE_VARIATION.md、finite-support/THEOREM.md (B)–(F)、ADJACENT §2、SUPPORT §3 はそれぞれのレビュー済み・引用元として整合性を確認したのみで再証明していない。
4. **区間証明の経験的マージン:** §3 の minor notes (i) — 二つの除算分母の正性は実行時の計測マージンに支えられている。決定論的実行ゆえ `PASS 836585` は成立するが、文書上の証明はない。
5. **生きた文書である点:** 本レビューは上記 SHA-256 の版に対するものである。

## 7. 再現方法

```
cd …/unified-k/wave3/teamB_localization
clang++ -std=c++17 -O3 -ffp-contract=off verify_terminal_two.cpp && ./a.out   # PASS 836585
python3 -B verify_strong_exposure.py                                          # PASS 29948
```

数値補助検査（repo 外・scratch 親）: `audit_final.py`, `audit_qclaim.py`, `audit_mech.py`, `audit_tt.py`（いずれも `python3 -B <file>` で再実行可能）。logR 計測用計装バイナリは `/tmp/vt2_instr.cpp`（`min(1−x.h)=2⁻¹⁰`, `max|k|=7` を出力）。

---

### English summary (for the delegating thread)

**Verdict: conditionally valid; the answer to "can we conclude the last three equal under full activation" is YES.** I audited every boundary and inequality in the four files. Chain: TERMINAL_GLOBAL gives `Y_{m−1}=Y_m=x` (k≥8, `n(θ_1(1))>0`, implied by full activation); TERMINAL_TWO excludes `Y_{m−2}>x` under full activation; STRONG_EXPOSURE's terminal implication excludes the bypass `Y_{m−2}<x` whenever `Y_{m−1}=Y_m` (k≥4, no full activation needed, as the doc claims). The three cases are exhaustive, so `Y_{m−2}=Y_{m−1}=Y_m`.

Highlights: (1) The key bound `Q≥(1−t/x)₊` "by the preceding high contact" is correct and I reconstructed its proof: `Y_{m−2}>x ⟺ U∈(c_{j−1},c_j)`, where `D=E(U)/q≥U` (rank-0 term), which is equivalent to the bound; it fails without the hypothesis (8046/17197 violations), confirming the attribution. (2) The tied case puts the top cutoff exactly at `c_{m−1}` (`θ_m(1)=c_{m−1}`), a boundary point both docs handle correctly ("approached from the left"). (3) "Full activation implies `1/q−1−Z<K(1−x)`" is correct — in fact rank-1 activation alone suffices (`n_K(u)=(K−M/(qu))⁺` on `(0,c_1]`, `θ_1(1)≤1−Y_max≤1−x`). (4) Both verifiers reproduce exactly (`PASS 836585`, `PASS 29948`); all interval bound directions in the C++ checker check out, including the subtle monotonicity cases; an instrumented run shows logR denominators `≥2⁻¹⁰` and `|k|≤7`, far inside the doc's claimed margins, so the 1e-10 padding is sound. (5) STRONG_EXPOSURE's main inequality proof checks out line by line (perturbation algebra, all reserve cases, attainment contradiction), as does the terminal implication including the `u≤c_j` edge case. Reservations: the frozen-certificate unfolding behind TERMINAL_TWO's stationarity/(1) is not fully re-derived (same reservation as TERMINAL_REVIEW); "full high activation" is never defined locally (natural reading: all positive ranks strictly active at H=1); two division-denominator positivities in the C++ rest on empirical margins of the deterministic run.
