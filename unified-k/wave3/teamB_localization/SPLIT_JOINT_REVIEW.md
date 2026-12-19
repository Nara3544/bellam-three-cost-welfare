# SPLIT_JOINT.md / verify_split_joint.py 独立監査

対象: [SPLIT_JOINT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_JOINT.md)  
対象 SHA-256: `0122db8a8f2136e7899163c2eb4db0f144d0cd8db13db1441e011e932e709d97`  
対象: [verify_split_joint.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_split_joint.py)  
対象 SHA-256: `08d1e715c3fd4e9ad704400907ec1c290a603e48e6efcd5a6de4fc3fe9524e11`

照合先: [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md) (SHA-256: `6319ce01b727d7b57a580e704ed8b60f7ded5cecec5ff42d947bfe69d61791e4`)、[SPLIT_CAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_CAP.md) (SHA-256: `121622192fcbf3a3bacc40dea9f3a20154312bdb8b284e4006278452d0736160`)、[TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md) (SHA-256: `7272bbbabb7c02aa9791fbf808003fb9ed752b3cfae9cb896faa451b20552956`)、[SPLIT_HAZARD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_HAZARD.md) (SHA-256: `21d3735109fed93ec686a074436a59ba27b56c4610c7bce5340cfa22bd6f9c12`)

## 判定

**条件付きで妥当。** 本文の代数変形・有限補正・witness 構成・区間方向・ボックス分割を独立に数値検証し、反例・符号誤り・界の向きの誤りは見つからなかった。`verify_split_joint.py` は `PASS witness 10 444`、`PASS witness 13 436`、`PASS 2385`、`PASS 431`、`PASS 811` を完全に再現する（本文の "Observed box counts 2385, 431, 811" と一致）。

留保: (i) 不等式 (1) の導出は TAIL_MOTION の unfolding 論証に完全に依拠しており、本研究レビューでも unfolding 恒等式の完全な再導出は行っていない；(ii) witness m=9 (10 costs) のルートスコア余裕が約 1.00001 と極めて薄い；(iii) `a` の選択式が一般制約 `a≤min(1,(Dt+ρZ)/B)` を常に満たすかはコード内で assert されていない；(iv) 結果は last strict split における必要条件のみで、より小さい split を排除しない（本文も明記）；

## 1. 再現性（Reproduction）

```
$ python3 -B verify_split_joint.py
PASS witness 10 444
PASS witness 13 436
PASS 2385
PASS 431
PASS 811
```

本文の "Observed box counts 2385, 431, 811" および "PASS witness" 出力と完全に一致。✓

三つの (κ,m) レジーム `(455,8)`、`(444,11)`、`(436,0)` は本文の `(4.55,8)` for k=8,9、`(4.44,11)` for k=10..12、`(4.36,∞)` for k≥13 と一致。m=0 は「無限大（補正なし）」を表す。✓

## 2. 代数変形の監査（(1)→(2)→(3)）

### 2.1 不等式 (1) の導出

TAIL_MOTION の tracked-node ローカルソース `d−(K−n(v))(1+t)−Σ_prefix zᵢnᵢ` に対し、prefix child scores ≤N より `Σ_prefix zᵢnᵢ ≤ Nt`。したがって

```
source ≥ d−K(1+t)+n(v)(1+t)−Nt = d−K(1+t)+N+(1+t)(n(v)−N)
```

右辺は本文の主張と**等号**で一致（`−Nt = −tN`）。✓

direct tail children の重み `w_i = z_i/(E(v_i)/q) ≥ z_i/(s+Z)`（TERMINAL_GLOBAL の high cutoff block formula より `E/q ≤ s+Z`）と、z 加重平均が R=n̄ であることから

```
Σ_tracked w(n(v)−N) ≥ B(R−N)/(s+Z)
```

✓。非正微分条件 `B·R + B·H + Σ_tracked w·source ≤ 0` に `H≥W+P`、`W≤B/D` を代入して整理すると

```
DP+B+DR+N+ρ(R−N)+Kh−K(1+t) ≤ 0,   ρ=D(1+t)/(s+Z)
```

これは本文の式 (1) と一致。✓（10000 ランダムサンプルで数値確認）

### 2.2 (1)→(2) の変形

`R≥N`、`ρ(R−N)≥0`、`N≥K(1−h/D)` より:

```
Kh ≤ K(1+t)−DP−B−N(D+1)
   ≤ K(1+t)−DP−B−K(1−h/D)(D+1)
⟹ h ≥ D[D−t+(DP+B)/K] = D[s+(DP+B)/K] ≥ D[s+(DP+B)/κ]
```

本文の式 (2) と一致。✓（10000 ランダムサンプルで数値確認、`κ≥K` の場合も含む）

### 2.3 係数和の主張（high equality の利用）

`DR+N+ρ(R−N) ≥ (D+a)(C+KI)/Z+(1−a)N` の根拠: 両辺の係数和はともに `D+1`、かつ LHS の R 係数 `D+ρ` が RHS の R 係数 `B(D+a)/Z` 以上であることが `a≤min(1,(Dt+ρZ)/B)` から従う。

- 係数和: LHS = `(D+ρ)+(1−ρ) = D+1`、RHS = `(D+a)t/Z+(1−a)+(D+a)B/Z = (D+a)Z/Z+1−a = D+1` ✓
- R 係数条件: `(D+ρ)Z−BD = Dt+ρZ ≥ Ba` ⟺ `a≤(Dt+ρZ)/B` ✓

（10000 ランダムサンプルで数値確認）✓

### 2.4 式 (3) の導出と t に関する凹性

式 (3) の tに関する2階微分を解析的に計算:

```
d²f/dt² = h · d²c/dt² = h · 2(a−1)/D³ ≤ 0   (since a≤1, h≥0)
```

他の項はすべて t について線形。したがって f は t について凹。✓（10000 サンプルで数値確認）

	break point `t=z−1/10` は `B≥max(1/10,z−t)` の切り替わり点。コードは `T`、`tmax=min(M,Z−B)`、および `z−B` が区間内ならその点もテストする。凹関数の最小は端点で達成されるため、これは十分。✓（5000 サンプルで凹性を数値確認）

## 3. 有限補正（Finite corrections）の監査

### 3.1 Prefix weight bound `P ≥ L+L²/(2m)`

左矩形和 `Σ Δp_i/(s+p_{i−1})` は `1/(s+p)` が減少関数であることから `log(1+t/s)` を上から抑える。各項について `Δp/(s+p) = exp(ΔL)−1 ≥ ΔL+(ΔL)²/2`（`ΔL=log(1+Δp/(s+p))`）。総和 `ΣΔL = L`、Cauchy-Schwarz より `Σ(ΔL)² ≥ L²/m`。したがって `P ≥ L+L²/(2m)`。✓（10000 サンプルで数値確認）

### 3.2 `log C ≥ A+A²/(2m)`

`C=1/q=1/Π(1−a_i)` より `log C = −Σlog(1−a_i) ≥ Σa_i+Σa_i²/2 = A+Σa_i²/2 ≥ A+A²/(2m)`（Cauchy-Schwarz）。✓（10000 サンプルで数値確認）

### 3.3 A の下界 `A ≥ min(Z,M)/(1−h)+(Z−M)₊/(1−max(s,h))`

`z_i=a_iY_i` より `a_i=z_i/Y_i`。全 i で `Y_i≤1−h`、tail で `Y_i≤1−s`。prefix の z 合計は `t≤M` なので、`min(Z,M)` までは弱い界 `1/(1−h)`、残り `(Z−M)₊` には強い界 `1/(1−max(s,h))` を適用。✓（10000 サンプルで数値確認）

### 3.4 単調性の主張

- `(s+t)P(t,s)−t` が t について増加、s について減少: 数値確認済み（10000 サンプル）。✓
- `exp(p)−1−Z` の Z に関する単調性: `dp/dZ ≥ 1/(1−h) > 1` より `d/dZ[exp(p)−1−Z] = exp(p)·dp/dZ−1 > 0`。✓

### 3.5 DP+B の下界 `(S+T)P(T,S)+z−T`

`(s+t)P(t,s)−t ≥ (S+T)P(T,S)−T`（t=T, s=S で最小）より `(s+t)P ≥ (S+T)P(T,S)−T+t`。したがって `DP+B = (s+t)P+B ≥ (S+T)P(T,S)+(t+B)−T = (S+T)P(T,S)+Z−T ≥ (S+T)P(T,S)+z−T`。✓（10000 サンプルで数値確認）

## 4. Witness の監査

`witness(m,K)` は m+1 個のコスト（0 を含む）を持つ diagonal seller を構成し、`calc(1,m+1,4)>1` を assert する。

独立な浮動小数点実装で再検証:

| witness | costs | K | root score | 余裕 |
|---------|-------|---|-----------|------|
| m=9 | 10 | 4.44 | 1.0000101225 | ≈10⁻⁵（極めて薄い）|
| m=12 | 13 | 4.36 | 1.0071791366 | ≈7×10⁻³ |

- カットオフ式: コードの `1−x·P[j−1]+P[j−1](x·a[j]−u) = 1−x·P[j]−P[j−1]·u` は本文の `1−xP_j−P_{j−1}u` と一致（`P[j]=P[j−1](1−a[j])`）。✓
- 再帰: 非 root で `n = K·E−d + Σ u·child_score`、`E` で除算。root（`i=m+1>m`）では `q·Σ u·child_score`。本文の記述と一致。✓
- 深さ 4 で打ち切り、戻り値を 10⁻⁸ の倍数に床関数で丸め: 非負性より下界を与える。✓
- `assert d<K*(1−x)`: first branch activation の条件。✓

**懸念:** m=9 の witness の余裕が約 10⁻⁵ と極めて薄い。有理数演算（`Fraction`）では厳密だが、構成パラメータ `a_i=(30m+45i−5i²//m)/(100m²)` のわずかな変更で結果が変わりうる。ただしコードは有理数で厳密に計算しており、assert を通過している。

## 5. 区間方向（Interval directions）の監査

| 量 | 下界に使う値 | 上界に使う値 | コード | 方向 |
|-----|------------|------------|--------|------|
| Z | z（box lower）| Z（box upper）| `exp_lower(z)` で h 下界 | ✓ |
| s | s（box lower）| S（box upper）| `log_lower(T,S)` で P 下界 | ✓ |
| h | low（refined lower）| S（≤s_upper）| `min(low*c,S*c)` | ✓ |
| t | T=17/100 | tmax=min(M,Z−B) | 端点テスト | ✓ |
| D=s+t | s+T | — | `D=s+T` | ✓ |
| B | max(1/10, z−t) | — | `max(B,z-t)` | ✓ |
| Z 分母 | — | Z（upper）| `L/Z` など | ✓ |

- `min(low*c, S*c)`: 係数 c の符号に応じて h の peor case を正しく選択。✓
- `tmax=min(M,Z−B)`: 実際の B≥1/10 より `Z−B ≤ Z−1/10` なので、コードの tmax は真の最大 t 以上。凹関数をより広い区間でテストするのは保守的（安全側）。✓
- ボックス分割: `i=0 if (Z−z) >= 4*(S−s) else 1`。Z 区間が s 区間の 4 倍以上のとき Z を分割。最小幅 10⁻⁵ で `ValueError`。✓
- `if Z<=T+B: return True`: B>1/10（strict）より `Z≤T+1/10` なら `t=Z−B<T`。コードは B=1/10 を下界として使う保守的な判定。✓
- `if not z: return False`: z=0 では初期 h 下界が 0 で排除不能、分割が必要。✓

## 6. TAIL_MOTION / SPLIT_CAP との整合性

| 項目 | TAIL_MOTION / SPLIT_CAP | SPLIT_JOINT | 整合性 |
|------|------------------------|-------------|--------|
| split の選択 | last strict split | Same | ✓ |
| t の事前界 | t<3/10 (M=3/10) | M=3/10 を使用 | ✓ |
| B の事前界 | B>1/10 | B=Q(1,10) を下界として使用 | ✓ |
| N,R,C の記法 | N=n₀, R=n̄, C=1/q=1+Z+Kh | Same | ✓ |
| D,s,h の記法 | D=s+t, s=1−x, h=d/K | Same | ✓ |
| κ | 91/20=4.55 | レジームに応じて 4.55/4.44/4.36 | ✓ |
| high equality | C+KI=tN+BR | (3) の導出で使用 | ✓ |
| deficit I | SPLIT_CAP で定義 | (3) の `(D+a)I/Z` 項、12 slices で評価 | ✓ |
| H 下界 | log(1+Z/(1−x)) | P=L+L²/(2m) で prefix 部分を強化 | ✓ |
| F test | DH/κ+s−s/D≤0 | `(DP+B)/K+s−S/D>0` で排除 | ✓ |
| unfolding 規約 | TERMINAL_GLOBAL | 暗黙的に使用（再導出なし）| △ |

## 7. verify_split_joint.py のコード監査

### 7.1 `exp_lower` / `log_lower`

- `exp_lower(z)`: degree-10 Taylor 和 `Σ_{i=0}^{10} z^i/i!`。z≥0 で exp(z) の下界。✓
- `log_lower(z,r)`: `y=z/(z+2r)` として `2Σ_{i odd,1≤i≤63} y^i/i`。これは `2 atanh(y) = log((1+y)/(1−y)) = log(1+z/r)` の正項 Taylor 下界。✓

### 7.2 `check` 関数のフロー

1. `Z≤T+B` → 排除（t<T）
2. `z=0` → 分割が必要
3. 初期 h 下界: `(exp(z)−1−z)/K`
4. 5 回の refinement: `p = min(z,M)/(1−low)+(z−M)₊/(1−max(s,low))`、m>0 なら `p+=p²/(2m)`、`low=(exp(p_floored)−1−z)/K` を 10⁻⁵ で床関数丸め
5. `low≥S` → 排除（h<s≤S に矛盾）
6. F test: `((S+T)P+z−T)/K+s−S/D>0` → 排除
7. (2) から h 下界更新: `low=max(low, D[((S+T)P+z−T)/K+s])`
8. `low≥S` → 排除
9. h を 10⁻⁵ で床関数丸め
10. (3) test: `a=min(1,D(T+z(1+T)/(S+z))/(Z−T))`、`done(0)` で I=0 の場合をテスト
11. 12 slices で I の下界 `extra` を計算、`done(extra)` で再テスト

各ステップは本文の記述と一致。✓

### 7.3 潜在的な問題点

1. **`a` の制約未チェック**: コードは `a=min(1,D*(T+z*(1+T)/(S+z))/(Z-T))` を計算するが、これが一般制約 `a≤min(1,(Dt+ρZ)/B)` を満たすかは assert していない。本文の再現セクションはこの特定の a 式を指定しているが、証明の妥当性には `a` が制約を満たすことが必要。数値的には問題が表面化していない（全ボックスで PASS）が、明示的な検証がない。

2. **`p>=4:return True` の根拠**: refinement ループ内で `p≥4` なら排除。本文は "Exponents ≥4 are impossible by C≤(κ+1)Z and Z≤4"（SPLIT_CAP より）と説明。`C=1+Z+Kh≤1+Z+κs≤1+4+4.55=9.55` だが `C≤(κ+1)Z` は `Z≥C/(κ+1)` を意味し、`exp(p)≤C` と `p≥4` から `exp(4)≤C≤(κ+1)Z`、すなわち `Z≥exp(4)/(κ+1)≈54.6/5.55≈9.8>4` となり Z≤4 に矛盾。✓

3. **`witness` の `assert n>=0`**: 再帰中で `n=K*E−d` が非負であることを assert。これが成立しない場合 witness は無効。全ケースで通過。✓

4. **m=0 の扱い**: `if m: p+=p**2/(2*m)` および `if m: P+=P**2/(2*m)`。m=0 のときは二次補正をスキップ（無限大 m に対応）。ゼロ除算を回避。✓

## 8. 所見と異議（Findings and Objections）

### 所見（Findings）

1. **代数変形はすべて正しい。** (1)→(2)→(3) の各ステップを独立に数値検証（各 10000 サンプル）し、すべて一致。係数和の主張、R 係数の大小関係、凹性（`d²f/dt²=2h(a−1)/D³≤0`）も確認。

2. **有限補正は厳密。** `P≥L+L²/(2m)`、`log C≥A+A²/(2m)`、`A≥min(Z,M)/(1−h)+(Z−M)₊/(1−max(s,h))` をすべて独立に数値検証（各 10000 サンプル）。Cauchy-Schwarz の適用も正しい。

3. **区間方向はすべて正しい。** 下界・上界の選択、`min(low*c,S*c)` の peor-case 処理、`tmax` の保守性、ボックス分割の比率 — すべて適切な方向。

4. **再現性は完全。** `PASS 2385, 431, 811` および両 witness の PASS を確認。本文の記述と一致。

5. **TAIL_MOTION/SPLIT_CAP との記法・結果の整合性は高い。** N,R,C,D,s,h,κ,I の使用法は先行文書と一致。

### 異議・留保（Objections and Reservations）

1. **不等式 (1) の導出は unfolding 論証に完全に依拠:** TAIL_MOTION と同様に、unfolding 恒等式の完全な再導出は本研究レビューでも行っていない。(1) 自体は代数的に正しいが、その前提となる微分・unfolding の正当性は TAIL_MOTION/TERMINAL_GLOBAL のレビューに依存する。

2. **Witness m=9 の余裕が極めて薄い（≈10⁻⁵）:** 浮動小数点での独立再実装では root score = 1.0000101225。有理数演算では厳密だが、パラメータ `a_i` の分子 `30m+45i−5i²//m` の整数除算 `//` の挙動に敏感である可能性がある。堵牢性の確認が望ましい。

3. **`a` の選択式が一般制約を満たすか unverified:** コードの `a=min(1,D*(T+z*(1+T)/(S+z))/(Z-T))` が証明に必要な `a≤min(1,(Dt+ρZ)/B)` を常に満たすか、コード内で assert されていない。数値的には全ボックスで PASS しているが、明示的な検証の追加が望ましい。

4. **結果は必要条件のみ:** 本文も明記しているが、この証明は last strict split で t≥17/100 を排除するのみで、より小さい t の split や、last でない split については何も述べない。

5. **「線形ログ項の微分は L と L−t/s」の記述が不明瞭:** 本文 "For the linear log term the derivatives are L and L−t/s" は、`(s+t)L` の s 微分が `L−t/s` であることは確認できるが、t 微分は `L+1` であり `L` ではない。文脈から意図は推測できるが、記述が不正確である可能性がある。

6. **`P` の記法のオーバーロード:** 本文では `P` が (a) prefix weight の下界、(b) witness 内の survival probability `P_j`、の二つの意味で使われている。witness セクションで "where P_j is survival, unrelated to the weight bound above" と注記されているが、記号の衝突は紛らわしい。

## 再現方法

```
cd …/unified-k/wave3/teamB_localization
python3 -B verify_split_joint.py
# 期待出力:
# PASS witness 10 444
# PASS witness 13 436
# PASS 2385
# PASS 431
# PASS 811
```

独立チェッカー（セッション scratch の /tmp、repo 外）:
- `/tmp/verify_split_joint_independent.py`（代数変形 (1)→(2)、係数和、DP+B 下界、単調性、A 下界、log C 下界、P 下界 — 各 10000 サンプル）
- `/tmp/verify_split_joint_concavity2.py`（凹性、2階微分、witness 再実装 — 各 5000〜10000 サンプル）

---

### 日本語サマリー

**判定: 条件付きで妥当。** SPLIT_JOINT.md は TAIL_MOTION の full-activation 設定において last strict split で t<17/100 を証明する。監査の結果、反例・符号誤り・界の向きの誤りは見つからなかった。

**確認した核心部分:**

1. **代数変形:** (1)→(2)→(3) の全ステップを独立に数値検証（各 10000 サンプル）。係数和 `D+1` の等価性、R 係数の大小、凹性 `d²f/dt²=2h(a−1)/D³≤0` — すべて正しい。

2. **有限補正:** `P≥L+L²/(2m)`（左矩形+Cauchy-Schwarz）、`log C≥A+A²/(2m)`、`A≥min(Z,M)/(1−h)+(Z−M)₊/(1−max(s,h))` — すべて独立に検証済み。

3. **Witness:** 10-cost (K=4.44) と 13-cost (K=4.36) の diagonal seller を独立に再実装し、root score >1 を確認。ただし m=9 の余裕は約 10⁻⁵ と薄い。

4. **区間方向:** 下界・上界の選択、`min(low*c,S*c)`、`tmax` の保守性、ボックス分割 — すべて正しい方向。

5. **再現性:** `PASS 2385, 431, 811` を完全再現。

**異議・留保:** (i) 不等式 (1) は unfolding 論証に依拠（再導出未実施）; (ii) witness m=9 の余裕が約 10⁻⁵ と極めて薄い; (iii) `a` の選択式が一般制約 `a≤min(1,(Dt+ρZ)/B)` を満たすかコード内で未検証; (iv) 結果は last strict split の必要条件のみ; (v) "derivatives are L and L−t/s" の記述が不正確な可能性; (vi) `P` の記法が prefix weight と survival probability で衝突。
