# FIRST_GLOBAL.md / verify_first_global.cpp 独立監査レポート

監査対象: [FIRST_GLOBAL.md](FIRST_GLOBAL.md)  
対象 SHA-256: `dbcc7295b4daa8fa40aec4566885ca799947791e4ec0277dd126d0cfdba2cd66`  
監査対象: [verify_first_global.cpp](verify_first_global.cpp)  
対象 SHA-256: `c2663df5e1625c39745d543e39565e6c57020fe09e261eafe361df50b3d4b2b0`

照合先: [TERMINAL_GLOBAL.md](TERMINAL_GLOBAL.md), [FIRST_SIGN.md](FIRST_SIGN.md), [FIRST_IDENTITY.md](FIRST_IDENTITY.md), [UNIFORM.md](UNIFORM.md), [EXPOSURE.md](EXPOSURE.md), [HYBRID_BOX.md](HYBRID_BOX.md), [LAST-SPLIT.md](../../../continuous/rate/LAST-SPLIT.md), [TRUE-RADIAL.md](../../../continuous/rate/TRUE-RADIAL.md), [FAMILY-INTERIOR.md](../../../continuous/rate/FAMILY-INTERIOR.md), [DIAGONAL_TELESCOPING.md](../../../prover/DIAGONAL_TELESCOPING.md), [verify_first_rational.py](verify_first_rational.py)

監査方法: 数学の各ステップを独立に再構成し、一般非対角インスタンス（Y₁ が厳密最大）上のツリーを Python で構築して主要恒等式を数値検証（乱数 2000 試行以上）。C++ チェッカーは指定コマンドでコンパイル・実行し、区間演算の各界の向きを地面真値との比較で検査。発見した界方向のバグについては修正版を作成して PASS への影響を測定。コンパイル・実行・検証はすべて `/tmp` で実施（git 操作なし、リポジトリへの書き込みは本レビュー文件のみ）。

---

## 判定（Verdict）

**条件付き合格（substantially correct）**。数学の再構成・主要恒等式の数値検証・gain bound・suffix 恒等式 (1)・chord の向き・最終テストの論理、いずれも健全であることを確認した。`PASS 5981417` は指定コマンドで完全再現した（0.55 秒）。

**ただし verify_first_global.cpp に区間界の向きのバグを 2 件発見した。** いずれも界を不当に狭める（= 棄却を過剰にしやすくする）方向であり、形式的な健全性（soundness）に影響する。修正版（2 件とも修正）を作成して再実行したところ `PASS 11181047` となり、最終結論（全箱棄却）は変わらないことを確認した。したがって**結論は正しいが、現行コードの一部の棄却は無効な界に依拠しており、形式的検証としての完全性を主張するなら修正が必須である。**

---

## 1. 数学の再構成と数値検証

### 1.1 セットアップ恒等式（831/831 PASS）

一般非対角 seller（Y₁ = x が厳密最大、yᵢ = Yᵢ/x < 1 for i>1）を乱数生成し、adverse-tie カットオフからツリーを構築して以下を確認:

| # | 恒等式 | 結果 |
|---|--------|------|
| 1 | δ = C−1−r−a = M/(qx)（a = Σaᵢyᵢ） | ✓（構成子で assert） |
| 2 | Σ_nonroot w(1−h) = a − rH | ✓ 831/831 |
| 3 | u/r ≤ H ≤ A/r | ✓ 831/831 |
| 4 | KG = C + δH（K = (C+δH)/G） | ✓ 831/831 |

恒等式 2 の導出を確認: G = Σw(r+β) with β = 1−h+Σgᵢ、辺フロー Σw_u·g_{uv} = Σw_v(r+b_v) = G（根からの辺は a = Σaᵢyᵢ を寄与）より G = a + Σw(b−1+h)、したがって rH = a − Σw(1−h)。✓

恒等式 4 の導出: TRUE-RADIAL (1) の B/L = ((1+r)/q + (d₀+d₁r)H)/G において、非対角一般化で d₀+d₁r = (1+r)(1/q−1) − A が (1+r)(1/q−1) − a に置き換わることを確認（1/q−1 = Σaᵢ/Pᵢ の telescoping を使用）。✓

### 1.2 Gain bound G ≤ g = A + ∫_u^A p²/[2(r+p)]dp（839/839 PASS）

任意カットオフを許す一般化された gain bound を、乱数非対角インスタンス 839 件で数値検証。**違反 0 件**。積分の閉形式 (A²−u²)/4 − r(A−u)/2 + r²log((r+A)/R)/2 も FIRST_SIGN と一致することを確認。

証明スケッチ（doc の "Gain bound allowing arbitrary cutoffs" 節）については、以下を確認:
- 第一レベル子について h ≥ P_{i−1}yᵢ のみを使う制限は、下位親では上側カットオフ v−(v−cᵢ)/(1−aᵢ) が高くなりうるため必要、という記述は整合的
- LAST-SPLIT §2 の telescoping 恒等式による full ratio の界 [p(1−yᵢ)+p²/2]/[r+p+1−yᵢ] は、LAST-SPLIT §2 の n_i(t) の界 0≤n_i(t)≤1+p_i と整合
- p≤1 で ≤1、p>1 では p²/2≤r+1 を要するという場合分けは代数的に整合
- "r≥(A²/2+A³/6)/(κ−A−A²/2) at A≥7/5" の導出は doc に明示されておらず、完全な再導出は未実施（数値的には A∈[7/5,9/5] で r+1≥A²/2 を満たすことを確認）

### 1.3 Suffix 恒等式 (1)（604/604 PASS）

サフィックス（第一ランク葉を除いたツリー）について、ℓ=(v−c₁)/(1−c₁), z=R−uℓ, e=Σ_nonroot suffix wℓ, W=Σ_suffix w を計算し以下を確認:

| # | 恒等式 | 結果 |
|---|--------|------|
| (1a) | R(W−1)+e = a−u | ✓ 604/604 |
| (1b) | G−a ≤ Ae | ✓ 604/604 |
| (1c) | H = W−1+uΣ_suffix wℓ/z | ✓ 604/604 |
| (1d) | (1−u−u²/r)e ≤ a−RH+u²/r ≤ (1−u)e | ✓ 604/604 |

### 1.4 変分とアフィン feasibility の監査

「Vary r with hazards and y fixed, then vary u keeping R…」の節について:

- **r 変分**: x=1/(1+r) が変化し、コスト cᵢ=1−Pᵢxyᵢ がスケールする。アフィン写像 v↦1−(1−v)(x'/x)（1 を固定）の下で ℓ=(v−c₁)/(1−c₁) が不変であることを代数的に確認 ✓。受容確率 Fᵢ=q/Pᵢ は hazard 固定より不変 ✓。
- **u 変分（R 固定）**: r=R−u が変化。FAMILY-INTERIOR §2 の枠組み（第一 hazard 方向でサフィックス固定）と整合 ✓。
- 「preceding first price dominates higher bids whenever feasible」により高次 rank のカットオフが c₁ 以上で決まるという主張は、EXPOSURE.md の支配関係と整合的。
- 恒等式 (2) T−H=Σw(K−n(v))≤δΣw/(r+β) は FIRST_IDENTITY の unfolding ∂ᵣT=Σw(K−n(v)−δ') と n(v)≥K−δ/(r+β)（UNIFORM/FAMILY-INTERIOR）から従うことを確認 ✓。
- 恒等式 (3) K(1+e)=RT/(1−u)+δRΣ_suffix wℓ/z² は FAMILY-INTERIOR §2 の第一 hazard 停留恒等式と同型 ✓。
- 恒等式 (4) の導出（c₁ のみを上げる one-sided variation、smooth extension、FIRST_IDENTITY の rank-one 計算の援用）は、FIRST_SIGN.md の対応する議論と整合的。完全な再導出は未実施。

### 1.5 Chord の監査

FIRST_SIGN の chord bound 1/(r+b) ≤ 1/R−(b−u)/(R(r+A))（b∈[u,A]、凸性）を、FIRST_GLOBAL では β∈[u,A+1] に拡張: 1/(r+β) ≤ 1/R−(β−u)/(R(r+A+1))。✓（凸関数の弦は上界）

コードの chord 計算:
```
chord = H/R + u²(1+eu)/(r²R) − (G−RH)/(R(r+A+1))
```
の導出を確認: Σw/(r+β) ≤ H/R − Σw(β−u)/(R(r+A+1)) + 補正、Σwβ = G−rH（G=Σw(r+β) より）、Σw(β−u) = G−RH。第一葉（β<u）の補正は u/(rR)×質量、質量 ≤ u(1+e)/r より u²(1+e)/(r²R)。✓

棄却テスト `(dh*chord − t*(1+H) + H).h < 0` の向きを確認: dh·chord.h < t·(1+H.l) − H.h ≤ T−H を示し、δΣw/(r+β) ≤ dh·chord.h < T−H となって (2) T−H ≤ δΣw/(r+β) と矛盾。**向きは正しい** ✓。

---

## 2. verify_first_global.cpp の区間界方向監査

### 2.1 実行結果

```
clang++ -std=c++17 -O3 -ffp-contract=off verify_first_global.cpp && ./a.out
→ PASS 5981417（0.55 秒、doc 記載値と完全一致）
```

初期箱 A∈[0.125,2], r∈[0,4], u∈[0,1], H∈[0,128] の網羅性を確認:
- A≥1/(K+1)>1/8=0.125 ✓（K≤κ=4.55 より K+1≤5.55、1/5.55≈0.18）
- A<9/5=1.8（UNIFORM）、箱は [0.125,2] で余裕あり ✓
- r<4（gain bound、FIRST_SIGN と同様）✓
- H≤2κ/A<2·4.55/0.125=72.8<128 ✓
- 分割カットオフ 10⁻⁶、箱数上限 3×10⁷ ✓（doc の記述と一致）

### 2.2 発見したバグ

#### バグ 1（中〜高）: `d`（δ の下界）が `max(A.l,u.l)` を使っており不当に大きい

コード（54 行目）:
```cpp
I c=(1+r)*t,d=max((sq(A)/2).l,((1+r)*(t-1)-max(A.l,u.l)).l);
```

δ = (1+r)(1/q−1) − a であり、a ≤ A ≤ A.h より −a ≥ −A.h。したがって有効な下界は
```
d₂ = (1+r.l)(t−1) − A.h
```
であるべきところ、コードは `max(A.l, u.l)`（A の**下**端と u の**下**端の max）を減算している。max(A.l,u.l) ≤ A.h なので、コードの d₂ は有効な下界より**大きい**＝ δ を過大評価しうる。

比較: 同プロジェクトの [verify_first_rational.py](verify_first_rational.py)（FIRST_SIGN の Python 版）は正しく `a_hi`（= A.h）を使っている:
```python
d = max(a_lo * a_lo / 2, (ONE + r_lo) * (t - ONE) - a_hi)
```

数値実験: ランダム 20,000 点中 **52 件で d_code > δ_true** を観測（最大乖離約 0.44）。具体例: A∈[0.125,0.942], a=0.444, δ=2.090 ところ d_code=2.215。

影響: d は (i) activation 棄却 `d.l>=(k*r).h`、(ii) `kl=((c+d*H)/g).l`、(iii) `G=((c+d*H)/k).l`、(iv) テスト (v) の `R*(d/sq(r)+…)` に使われる。d が過大だとこれらすべてが**棄却しすぎる方向**に働き、feasible な箱を誤って棄却しうる（unsound）。

#### バグ 2（中）: `al`（a の下界）が分母に `H.h` を使っており不当に大きい

コード（60 行目）:
```cpp
I ah=A.h,al=max(u.l,(c-1-r-(k*g-c)/H.h).l);
```

a = C−1−r−δ ≥ c−1−r−δ、かつ δH ≤ κG−C ≤ κg−c より δ ≤ (κg−c)/H。したがって
```
a ≥ c−1−r−(κg−c)/H
```
区間下界（箱上の最小）には (κg−c)/H の**最大**、すなわち分子は c.l、分母は **H.l**（最小）を使う必要がある:
```
al = c.l − 1 − r.h − (κg−c.l)/H.l
```
コードは分母に **H.h**（最大）を使っており、減算量が過小＝ al が過大＝ a を過大評価しうる。

影響: al は `ah.h<al.l` 棄却、`dh` の計算、`e` の下界などに使われる。al が過大だとこれも棄却しすぎる方向に働く。

### 2.3 修正版による影響測定

2 件のバグを修正した版を作成して再実行（/tmp で実施、リポジトリ外）:

| 版 | d の界 | al の界 | 結果 | 訪問箱数 |
|-----|--------|---------|------|----------|
| 原版 | max(A.l,u.l) | H.h | PASS | 5,981,417 |
| bugs 1 のみ修正 | **A.h** | H.h | PASS | 11,071,253 |
| bugs 1+2 を修正 | **A.h** | **H.l**（H.l>0 ガード付き） | PASS | 11,181,047 |

**両修正版も PASS する**。すなわち、修正後（有効な界のみ使用）でも全箱が棄却され、最終結論は変わらない。原版が約 5.2M 箱少ないのは、バグによる不当に狭い界が過剰棄却を引き起こしていたためである。つまり原版の PASS は**結論としては正しいが、その一部の棄却は無効な界に依拠している**。

### 2.4 その他の界の向き（問題なしを確認）

以下の界は文書の記述とコードが整合し、向きも正しいことを確認:

| 界 | コード | 方向 | 検証 |
|-----|--------|------|------|
| t ≤ 1/q | `exp1(max(0,A.l−u.l))/(1−u.l)`.l | 下界 | exp(A−u)/(1−u) は A,u ともに増加（∂/∂u = e^{A−u}·u/(1−u)² ≥ 0）より最小は (A.l,u.l)。A.l<u.l 時は max(0,·) で exp(0)=1 が feasible 最小と一致 ✓ |
| c ≤ C | `(1+r)*t` | 下界 | t≤1/q, 1+r>0 より ✓ |
| g ≥ G | `(A.h+integral(A.h,r.l)−integral(u.l,r.l)).h` | 上界 | 被積分関数 p²/[2(r+p)] は p 増加・r 減少。A.h, r.l, u.l の選択は上界方向 ✓（1.2 節で数値確認済み） |
| kl ≤ K | `((c+d*H)/g).l` | 下界 | K=(C+δH)/G ≥ (c+dH)/g（**d が有効な下界であることが前提——バグ 1 により満たされない場合あり**） |
| G_lower ≤ G | `((c+d*H)/k).l` | 下界 | G=(C+δH)/K ≥ (c+dH)/κ（同上、d の有効性に依存） |
| ah ≥ a | `A.h` | 上界 | a=Σaᵢyᵢ ≤ Σaᵢ = A ≤ A.h ✓ |
| th ≥ 1/q | `((k*g+(1+r+A)*H)/((1+r)*(1+H))).h` | 上界 | C(1+H)=KG+(1+r+a)H より 1/q = [KG+(1+r+a)H]/[(1+r)(1+H)] ≤ [κg+(1+r+A)H]/[(1+r)(1+H)]。分子上端・分母下端 ✓ |
| dh ≥ δ | `min((k*r).h, ((k*g−1−r−al)/(1+H)).h)` | 上界 | δ<Kr≤κr ✓；δ=(KG−1−r−a)/(1+H) ≤ (κg−1−r.l−al)/(1+H.l) ✓ |
| e 下界 | `max(0, (al−R*H+u²/r).l, ((G−ah)/A).l, ((G−R*H+u²/r)/(1+A)).l)` | 下界 | (1) より e≥(a−RH+u²/r)/(1−u)≥a−RH+u²/r（弱い方）、G−a≤Ae より e≥(G−a)/A、(1+A)e≥G−RH+u²/r より ✓ |
| eu 上界 | `(A−u).h` および `(A−R*H+u²/r)/den`.h（den>0 時） | 上界 | e≤a−u≤A−u ✓；(1−u−u²/r)e≤a−RH+u²/r より ✓ |
| chord | 1.5 節参照 | 上界 | ✓ |
| 最終テスト | `(1+u−r−A+(2+u)*e−(1+H)*F/I(kl,k.h)).l>0` | (4) と矛盾 | F=(2R/(1−u)−1−r)·[t,th]+1+r+A は q_inv=1/q を代入すると 2R/((1−u)q)−(1+r)/q+1+r+A = [2R/((1−u)q)−δ]+(A−a) ≥ (4) の対応項（A≥a より）。A を a の上界として使う方向も正しい ✓ |

### 2.5 数値プロトコルの照合

HYBRID_BOX.md の区間演算プロトコル（lo/hi の 2⁻⁵¹ 相対 + 2⁻¹⁰⁰⁰ 絶対 widening、`operator/` の分母正チェック、exp1 の次数 10 Horner 下界、logR の frexp+atanh 次数 23 + 1e-10 パディング）は verify_hybrid_box.cpp と**同一**であり、HYBRID_BOX.md "Numerical protocol" 節の記述と整合 ✓。doc が「HYBRID_BOX interval protocol (with the finer split cutoff 10⁻⁶, |k|≤26 for log reduction)」と述べているのもコードと一致（`w<1e-6`、frexp の k は |k|≤26 の範囲に収まる）✓。

---

## 3. 精密な異議（Precise objections）

### 異議 1（高）: `d` 下界の方向バグ — `max(A.l,u.l)` は `A.h` であるべき

verify_first_global.cpp:54。詳細は 2.2 節。δ の下界として無効な場合があり（20,000 点中 52 件で d>δ を観測）、activation 棄却・kl・G_lower・テスト (v) の健全性に影響する。修正版でも PASS することが確認されているため結論は変わらないが、形式的検証として修正が必須。

### 異議 2（中）: `al` 下界の分母が `H.h` — `H.l` であるべき

verify_first_global.cpp:60。詳細は 2.2 節。a の下界として無効な場合がありうる。影響はバグ 1 より小さい（修正による箱数変化約 11 万 vs バグ 1 の約 509 万）が、同様に修正が望ましい。なお H.l=0 の箱では除算ができないため、修正時はガードが必要（原版が H.h を使っている一面の理由はこれかもしれないが、その場合も H.l>0 の箱では H.l を使うべき）。

### 異議 3（低）: "r≥(A²/2+A³/6)/(κ−A−A²/2) at A≥7/5" の導出が不明

Gain bound 節で p>1 の場合に p²/2≤r+1 を示すために使われるこの r の下界は、doc に導出が示されていない。FIRST_SIGN の r≥A²/(2κ) とは別の、より強い界であり、どこから出るか（おそらく δ≥A²/2+A³/6 の精密化と δ<Kr の組合せと思われる）が明示されるべき。数値的には A∈[7/5,9/5] で必要な不等式 r+1≥A²/2 が成立することは確認した。

### 異議 4（低）: Gain bound の帰納証明スケッチの完全な再導出は未実施

"Gain bound allowing arbitrary cutoffs" 節の証明は、修正スコア ≤1+p の帰納、第一レベル限定の h≥P_{i−1}yᵢ、LAST-SPLIT §2 の telescoping による full ratio の界、比が ≤1 であることの除去論法、と多数のステップからなる。数値検証（839/839）では bound 自体は確認したが、各帰納ステップの完全な再導出は本監査では行っていない。特に「removing intensity of coefficient ≥1 cannot increase such a ratio」の論法は正しいが（係数 ≥1 のIntensity を除けば分子・分母とも減少し、比が 1 以下なら比は増加しない）、紙面の記述が簡潔なため読者には追いにくい。

### 異議 5（低）: 恒等式 (2)(3)(4) の unfolding 再導出は未実施

TERMINAL_REVIEW.md と同様の留保:(2) の ∂ᵣT unfolding、(3) の第一 hazard 停留恒等式、(4) の c₁ のみを上げる変分と smooth extension は、FIRST_IDENTITY.md / FAMILY-INTERIOR.md / FIRST_SIGN.md と整合的であり数値的にも矛盾しないが、unfolding 自体の完全な再導出は本監査では行っていない。

### 異議 6（情報）: 外部依存

以下は引用元に依存し、本監査では再証明していない: TERMINAL_GLOBAL.md（attaining seller の設定、frozen tree、Y_{m−1}=Y_m）、UNIFORM.md（A<9/5、activation ⇒ exp A−1<K、n≥K−δ/(r+b)）、FIRST_SIGN.md（r<4、chord）、FIRST_IDENTITY.md（J₁ の公式）、EXPOSURE.md（Yᵢ の定義、high equality）、FAMILY-INTERIOR.md（δ≥A²/2、厳密 activation）、k=8 witness による K≤κ=91/20。

### 異議 7（情報）: 「Then Y₁≤max_{i>1}Yᵢ」の文の読み

冒頭の "Then Y₁≤max_{i>1}Yᵢ" は TERMINAL_GLOBAL から直接従うものではなく（TERMINAL_GLOBAL は Y_{m−1}=Y_m のみを証明）、本ノートが背理法で証明しようとする**目標命題**である、と読める（「Suppose instead that x=Y₁ is strictly largest」以下がその背理法）。この読みで論理構造は整合するが、文面がやや紛らわしい。

---

## 4. 結論

数学の再構成は主要な恒等式（セットアップ 4 件、suffix (1a)–(1d)、gain bound、chord、最終テストの論理）について成功し、乱数非対角インスタンス上の数値検証ですべて確認された。`PASS 5981417` は完全再現した。

**しかし verify_first_global.cpp には区間界の向きのバグが 2 件ある**（異議 1・2）。いずれも界を不当に狭め過剰棄却を引き起こす方向であり、原版の PASS 5981417 はその一部が無効な界による棄却に依拠している。修正版（d に A.h、al の分母に H.l）では PASS 11181047 となり最終結論は維持されることから、**定理の結論自体は正しいと判断されるが、形式的検証としての健全性を主張するならコードの修正が必須である。**

---

### 日本語サマリー

**判定: 条件付き合格。結論は正しいが、C++ チェッカーに区間界の向きのバグが 2 件あり、形式的厳密性のため修正が必要。**

FIRST_GLOBAL.md は、k≥8 の attaining seller で第一高枝が活性（n(θ₁(1))>0）という条件の下、Y₁ が厳密最大になる場合を背理法で排除する（= Y₁≤max_{i>1}Yᵢ を示す）証明である。監査の結果:

1. **数学は健全**。セットアップ恒等式（δ=M/(qx), Σw(1−h)=a−rH, u/r≤H≤A/r, KG=C+δH）を乱数非対角インスタンス 831 件で、gain bound G≤g を 839 件で、suffix 恒等式 (1a)–(1d) を 604 件で数値検証し、すべて違反なし。r 変分・u 変分のアフィン不変性（ℓ 座標の保存）も代数的に確認。chord の向きと最終テストが (4) と矛盾する論理も正しい。

2. **PASS 5981417 を完全再現**（0.55 秒）。初期箱の網羅性・分割カットオフ・log 削減も doc の記述と一致。

3. **しかしコードに界方向のバグが 2 件**:
   - `d`（δ の下界）が `max(A.l,u.l)` を減算しており、正しくは `A.h` を減算すべき。これにより d が δ を過大評価しうる（ランダム 20,000 点中 52 件で確認）。FIRST_SIGN の Python 版（verify_first_rational.py）は正しく `a_hi` を使っており、それと不整合。
   - `al`（a の下界）の `(κg−c)/H` の分母が `H.h` であり、正しくは `H.l`（区間の最小）。これにより al が a を過大評価しうる。
   - いずれも**棄却を過剰にする方向**のバグであり、feasible な箱を誤って棄却しうる（unsound）。

4. **修正版でも PASS を確認**: 2 件とも修正した版は PASS 11181047（原版は 5981417）。bug 1 のみ修正で PASS 11071253。すなわち有効な界のみでも全箱棄却でき、最終結論は変わらない。原版が約 5.2M 箱少ないのはバグによる過剰棄却のためであり、原版の PASS は結論としては正しいが一部の棄却根拠が無効。

**推奨アクション**: verify_first_global.cpp の 54 行目の `max(A.l,u.l)` を `A.h` に、60 行目の `/H.h` を `/H.l`（H.l>0 ガード付き）に修正し、PASS 箱数が変わることを doc に反映すべき。
