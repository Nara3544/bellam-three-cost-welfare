# FIRST_SIGN.md / verify_first_sign.cpp 独立監査レポート

監査対象: [FIRST_SIGN.md](FIRST_SIGN.md), [verify_first_sign.cpp](verify_first_sign.cpp)
監査方法: TREE 系文書（[TRUE-RADIAL.md](../../../continuous/rate/TRUE-RADIAL.md), [DIAGONAL_TELESCOPING.md](../../../prover/DIAGONAL_TELESCOPING.md)）と [FAMILY-INTERIOR.md](../../../continuous/rate/FAMILY-INTERIOR.md) から数学を独立に再構成し、厳密有理数演算（Python `Fraction`）による独立ツリー実装で witness 上検証、さらに check() の Python 忠実移植による区間方向テストを実施。コンパイル・実行は `/tmp` で実施（git 操作なし）。

## 判定（Verdict）

**条件付き合格（substantially correct）**。数学の再構成は全段階で成功し、区間方向・コード・停留性の使用は ULP レベルの囲い込み隙間（異議1・2）を除いて健全である。`PASS 64127` は指定コマンドで完全再現した。ただし「Every basic operation is enclosed by nextafter」という再現性記述はコードと矛盾しており、形式的厳密性を主張するなら修正が必要である。

---

## 1. 再構成した数学の検証結果（すべて成功）

### 1.1 ツリーの囲い込み（"Enclosing the tree"）
独立実装（DIAGONAL_TELESCOPING.md の h/b/g/w 式から再帰的に構築、witness の節点数 65/129/257 = 1+2^(k-2) と一致）で以下を**厳密有理数で確認**:

- 根の rank-i 子の重みはちょうど a_i/(r+p_{i-1})（b = p_{i-1} が厳密に成立: `sum w(r+b) over root children == A` が厳密一致）
- 各辺の重み比 ≤ a_i/(r+p_{i-1})（子値 ≥ 直前コスト ⟹ h' ≤ P_{i-1} ⟹ b ≥ p_{i-1}、b は h について単調減少）
- 降順部分集合への単射と telescoping Π(1+a_i/(r+p_{i-1})) = (r+A)/r により **H ≤ A/r**（witness で数値確認）
- **L = u/r + log((r+A)/R) ≤ H**（左長方形、減少被積分関数）
- **G ≤ g = A + ∫_u^A p²/(2(r+p))dp**、積分の閉形式 (A²−u²)/4 − r(A−u)/2 + (r²/2)log((r+A)/R) を代数的に再導出して一致
- 余剰 excess ≤ y/R²（x−log(1+x) ≤ x²/2、−log(1−a)−a ≥ a²/2、r+p_{i-1} ≥ R）
- 深部節点の重み ≤ (G−A)/r（根の子が A を accounting）
- コードの `tail`（35 行目）が **まさに ∫_{u.l}^{a.h} x²/(2(r.l+x))dx の閉形式**であることを確認（積分区間拡大＋r 下限による正当な上界。方向は正しい）

### 1.2 −J₁ の三つの下界
FIRST_IDENTITY の J₁ = (1+H)/q + KW − δ·moment（最小化対角線上、∂ᵣT=1/q）から:

- **Bound 1**: 各節点 (R+ℓ)/z² ≥ 1/R + (1+2u)ℓ/R²（正のべき級数、f'(0)=(1+2u)/R² を確認）→ moment ≥ (R+1)/r²+(W−1)/R+(1+2u)e/R²。δ/R < K（δ<Kr, R>r）より V ≥ W−1 の代入で式が下がることを確認。witness で B1 ≤ −J₁ かつ B1 > 0 を厳密確認（k=8: B1=22.678 ≤ 23.418）
- **Bound 2 の停留恒等式**: δ·Σ_{v≥c₁} wℓ/z² = K(1+e)/R − T/(1−u)。**フルツリーの和と FAMILY-INTERIOR §2 のサフィックス木の和 Σc_i/z_i² が厳密に一致**することを独立に確認（差 0。ℓ^full = (1−u−h^full)/(1−u) = 1−h^suffix の対応、G=G₀+uJ, H=H₀+uH₁ も厳密一致）。witness での恒等式のずれは **T'/R と一致**（k=8,9,10 で diff 1.48e-6/3.24e-5/1.80e-4 vs T'/R 1.59e-6/3.23e-5/1.80e-4）— すなわち witness が丸め有理数で停留からわずかにずれていることによるもので、恒等式自体は停留点で厳密に成立
- **Bound 3**: z ≥ r より δ/r² ≥ K/R − T/((1−u)(1+e)) の導出を確認。B3 ≤ −J₁ かつ > 0 を witness で厳密確認（k=8: B3=19.588）
- コードの三テスト（f, t2, t3）が doc の三界に δ→d, K→k/K-区間 という**正しい方向の代入**となっていることを行ごとに確認

### 1.3 Radial rejection
- δ[D−(1+H)/(1+r)] ≥ 1+A(1+H)/(1+r) の導出を再構成（∂ᵣT=1/q と n≥K−δ/(r+b) から。δ'−δ/(1+r) = A/(1+r) の恒等式を確認）。witness で厳密成立（k=8: lhs 2.815 ≥ rhs 2.574）
- **n_raw(v) ≥ K−δ/(r+b_v) を全節点で厳密確認（65/129/257 節点で違反 0）**、n_raw ≥ 0 も全節点で成立
- 弦 bound 1/(r+b) ≤ 1/R−(b−u)/(R(r+A))（b∈[u,A]、凸性）と b<u の超過 ≤ u/(rR)、b<u なる節点が rank-1 leaf のみであること、其の総重量 ≤ u(1+e)/r（辺公式 g=u·ℓ_v）をすべて確認
- D ≤ slope(1+H)−J（G≥A と e≤g−rH による緩めを含む）を witness で確認
- Z = κg−1−r−A ≥ δ(1+H)（KG=C+δH から）の導出と、必要条件 Z(slope−1/(1+r))−1 ≥ ZJ/v+Av/(1+r) の導出（**/δv で割って Z を掛け、Z≥δv を使う**）を確認。コードの branch1（RHS の単調性を利用）と AM-GM branch（lhs² < 4zy）がいずれも健全な棄却論理であることを確認

### 1.4 数値クロス検証
- 独立実装の J₁ = **−23.4177 / −26.4709 / −29.1691**（k=8/9/10）が FIRST_PROOF.md の表（−23.418/−26.471/−29.169）と 6 桁一致 — ツリー実装と J₁ 恒等式の相互検証
- ∂ᵣT = Σw(K−n−δ') ≈ 1/q を witness で確認（差 3.5e-8/2.0e-6/1.4e-5、停留ずれと整合）
- witness での strict activation δ<Kr を確認（0.2527 < 0.4130 / 0.2527 < 0.3939 / 0.2527 < 0.3793）

### 1.5 コードの実行と区間方向
- `clang++ -std=c++17 -O3 -ffp-contract=off` でコンパイル・実行: **PASS 64127**（0.37 秒、doc 記載値と完全一致）
- check() の Python 忠実移植も **64127 箱**を訪問し完全一致（移植の忠実性を確認）。棄却内訳: positivity:f 15437, t2 4907, t3 663, radial:branch1 6994, amgm 2643, lhs<0 14, reject:c+dL>kg 1146, reject:d>kr/c>kA 248, reject:u>A 12。**FAIL なし、h<L と kl>k の棄却は一度も発火せず**
- witness を含む箱はすべて **positivity:f**（Bound 1）で解決されることを確認（不健全な不可能棄却では解決されていない）
- 区間方向テスト: ランダム 4000 点（無条件の方向 L≤H, g≥G, h1≥H, d≤δ, c.l≤C, kl≤K, B≥L+(G−A)/r, slope/J/Z の enclosure は**すべて合格**）、witness 周辺のランダム 900 箱（K≤κ 依存の方向 h≥H, h2≥H, h3≥H, T≥(1+H)/q, e≤e_true, V≥W−1, Z≥δv を含む**全 16 方向が合格**）

---

## 2. 精密な異議（Precise objections）

### 異議1（中）: `tail` 行（verify_first_sign.cpp:35）の plain double 演算は nextafter で囲まれていない
```
I tail=((p*p-w*w)/4-b*(p-w)/2+b*b*log1((p-w)/(b+w))/2).h;
```
`p*p`, `w*w`, `b*(p-w)`, `b*b` および `log1` の引数 `(p-w)/(b+w)` は**すべて生の double 演算**で、外向き丸めされていない。FIRST_SIGN.md の Reproduction 節「Every basic operation is enclosed by nextafter」という記述と**直接矛盾**する。ランダム 1,845,560 箱の実測で、`tail` が意図された厳密上界 ∫_{u.l}^{a.h} x²/(2(r.l+x))dx を**5290 箱（0.29%）で下回った**（キャンセル近傍で最大相対 4.4e-11）。
実害の評価: 箱の角 (A=a.h, u=u.l, r=r.l) では拡大 slack がちょうど 0 になるため、形式的には `g ≥ G` の保証がそこだけ欠ける。ただし実際の再帰では箱幅 ≥ ~1e-6 であり slack ~1e-6·scale が ULP 誤差 ~1e-16·scale を支配する。また有効点（minimizing diagonal）での棄却マージンは ≥1e-3 スケール（例: κ−K ≥ 4.55−4.5436 ≈ 0.0064、Bound 1 のマージン ≈ 20）である。4900 点の方向テストで `g < G` の実際の違反は**一度も観測されなかった**。つまり実用上は無害と考えられるが、**形式的保証は不在**である。修正案: 各 double 演算を `lo()/hi()` で囲むか、`tail` 全体を区間演算で評価する。

### 異議2（中）: 同種の箇所が他に2か所
- 38 行目 `I B=(I(u.h)/r+log1((p-w)/(b+w))+tail/r).h;` — `log1` の引数 `(p-w)/(b+w)` が生 double（下方に丸まると B が真の上界を下回りうる）
- 30 行目 `d=max((I(a.l)*a.l/2).l,((1+r)*(t-1)-a).l);` — `(t-1)` が生 double（上方に丸まると d が δ の下界を上回りうる）
実測 1.85M 箱で方向違反は観測されなかった（0 件）が、形式的保証はない。異議1とあわせて「Every basic operation is enclosed by nextafter」は**不正確な記述**である。

### 異議3（低・明確化を要求）: 停留性への依存は「検証している命題」の明示が必要
Bound 2・3 と radial rejection は**共同内点停留点**（= minimizing diagonal）でのみ有効である（恒等式 δΣwℓ/z² = K(1+e)/R−T/(1−u) は停留からずれると T'/R だけずれることを実測確認）。検証器の論理——「箱内の**仮想的** minimizing diagonal に対してのみこれらの界を使い、J₁≥0 となる minimizing diagonal が箱内に存在しないことを示す」——は健全であるが、FIRST_SIGN.md はこの命題の形を明示すべきである。「全点で J₁<0」を証明しているわけではない。

### 異議4（低・明確化を要求）: "every minimizing diagonal" は大域最小点を指す必要がある
K ≤ κ=91/20 の入力は、k=8 の有理 witness（K<4.55）+ FAMILY-INTERIOR の狭義減少（k_{m+1}<k_m）+「minimizing diagonal が K=K_D^(k) なる大域最小点であること」に依存する。タイトルの "at every minimizing diagonal" を局所最小点まで含む読みとすると、K≤κ が成り立たず証明は届かない。FIRST_PROOF.md の "K = K_D^(k)" という限定が有効であることをタイトルにも明示すべき。

### 異議5（低）: "A>1/4 ... by convexity" の正当化が不正確
g(A)=κ(A+A²/4)−(1+A) について必要なのは**単調性**（g'(0)=71/20>0 かつ g''>0 より [0,∞) で増加）であり、「convexity」だけでは不十分な記述である。結論（A>1/4）は正しい（g(1/4) = 1547/1280 − 5/4 < 0 を確認）。

### 異議6（低）: e の下界が導出より緩い
導出上は e ≥ (A−RH+u²/r)/(1−u) が得られる（1−h_v ≤ u+(1−u)ℓ で v≥c₁ では等号、v<c₁ では 1−h_v<u）ところ、doc とコードは弱い方 e ≥ max(0, A−RH+u²/r) を使用している。valid であるが緩い（witness で確認: k=8 で e=0.2177 vs 強い下界 0.2275 vs doc の下界 0.2065）。検証通過への影響はなし。

### 異議7（情報）: 外部依存（本監査の範囲外だが健全性に必要）
以下は引用元文書に依存し、本監査では witness 上で経験的にのみ確認した:
- K≤κ: k=8 witness + FAMILY-INTERIOR 狭義減少（witness で K=4.5436/4.4815/4.4328 ≤ 4.55 を確認）
- δ<Kr: FAMILY-INTERIOR Thm 1(1)（witness で確認、上記）
- n≥K−δ/(r+b) と n≥0: UNIFORM.md の raw 単調性帰納（witness の全節点で違反 0 を確認）
- A<9/5: UNIFORM.md（A>1/4 と r<4 は本監査で代数的に再導出済み）
- FIRST_IDENTITY.md の J₁ 公式と ∂ᵣT=1/q（witness で数値一致を確認、上記）

### 異議8（情報）: 依存文書の明確化
continuous/TREE.md（無限最悪買い手の構成木）は FIRST_SIGN.md の依存関係に**含まれない**。実依存は TRUE-RADIAL.md / FAMILY-INTERIOR.md / DIAGONAL_TELESCOPING.md / FIRST_IDENTITY.md / UNIFORM.md である。「TREE から数学を再構成せよ」という指示に対しては、FIRST_SIGN の "Enclosing the tree" 節の実体は TRUE-RADIAL/DIAGONAL_TELESCOPING の有限閾値木であり、そちらから再構成した（1.1 節）。

### 異議9（情報）: コンパイラ依存
結果は `clang++ -std=c++17 -O3 -ffp-contract=off` に固定されている。fast-math 系フラグや別コンパイラでの再現は保証されない（doc はコマンドを明記している点は良好）。

---

## 3. 結論

数学の再構成は全段階で成功し、独立厳密実装により witness 上で J₁<0（−23.42/−26.47/−29.17）、三つの下界の有効性と正値性、停留恒等式（ずれ = T'/R）、radial rejection の全ステップ、n≥K−δ/(r+b) を確認した。コードは指定コマンドで PASS 64127 を再現し、区間方向は 4900 点のテストで違反なし、witness 箱は健全な経路（positivity:f）で解決される。**ただし異議1・2により「全基本演算が nextafter で囲まれている」という形式的主張は偽であり、厳密検証としての完全性を主張するなら tail/B/d 行の外向き丸め修正が必須である。** それを除けば、区間方向・コード・停留性の使用に誤りは認められなかった。
