# LAST_REVIEW.md — LAST_SIGN.md / verify_last.py の独立監査

**判定: 合格（条件付き）。** UNIFORM.md を仮説として採用する限り、
stationarity の導出も verify_last.py の全区間評価も方向・厳密性とも正しい。
重大な誤りは発見されなかった。細部に 2 点の表現上の注記あり（下部）。

## 監査方法

- 解析的に全ステップを再導出（tree weights, telescoping, 単調性引数）。
- 精密な数値検証: `Fraction` による dual number（b に関する完全微分）で
  k=3..8 のランダム対角点 100 点以上において
  `dS_raw/db = -S_raw/(1-b) + qxN - qHd'` が**厳密に一致**することを確認。
  これにより stationarity 式 `0 = -1/(1-b) + qxN - qHd'` と
そこから出る `N = (1+H)(1+r)/(q(1-b)) - H` の代数も厳密確認済み。
- `python3 -B verify_last.py` を再実行: `PASS 2099` を再現。

## 確認した個別項目

1. **J_m の形**: (5) で j=m により `last(w)>m` の項が消え、
   `(1-c_m)/(1-a_m)=Px` より `J_m = N + H - Px·n_raw'(U_m+)`。正しい。
   右微分の選択は ordered side (R_{m-1}<1 ⇒ U_m>c_{m-1}) と整合。
2. **Px·D·n_raw'(U_m+) ≤ K-PN**: 結論は正しい（注記 1 参照）。
3. **D J_m ≥ (D+P)N + DH - K ≥ (1+r)N + DH - K**: `P ≥ 1-(A-b)` より正しい。
4. **N の 2 下界**: `N ≥ (1+r)/(qA)`（`1=S_raw=qxΣaᵢn(Uᵢ)≤qxNA` と単調性）および
   stationarity 由来の等式。ともに正しい。後者は H について単調増加
   （`(1+r)/(q(1-b))>1`）なので下界置き換えが有効。
5. **H 下界**: `H ≥ Σaᵢ/(r+p_{i-1}) ≥ log(1+A/r) = 2atanh(A/(A+2r))`。正しい。
6. **1/q 下界**: `1/q ≥ max(exp A, exp(A-b)/(1-b)) ≥ exp A`。正しい。
7. **activation**: `Ks≥d ⟺ (1+r)(1/q-1)-A ≤ Kr`。正しい。
8. **r≥1 のケース**: `(1+r)N ≥ (1+r)²e^A/A ≥ 4e > 91/20 ≥ K`。正しい
   （`e^A/A ≥ e` は A=1 で最小）。
9. **verify_last.py の全区間評価**:
   - `exponential`: 非負引数での 6 次 Taylor は下界（全項非負）。OK
   - `inv`: 実行可能部分（b≤A）上で `exp(A-b)/(1-b)` の最小が
     b=b_lo, A=max(A_lo,b_lo) にあることはスライス単調性で正しい。OK
   - activation 棄却: 左辺の下界 vs 右辺の上界（κ·R_hi）。K_D≤κ なので有効。OK
   - `logarithm`: 2atanh の 23 次奇数項までの打切りは下界（正項級数）、
     y=A_lo/(A_lo+2R_hi) は A について増加・r について減少なので方向正しい。OK
   - 第 2 の N 項: f(H,r,u,b) は箱上で各変数について単調増加
     （∂f/∂H=(1+r)u/(1-b)-1≥0）なので下界の合成が有効。OK
   - D 下界 `r_lo+max(0,A_lo-B_hi) ≤ r+A-b`（実行可能点 b≤A で）。OK
   - 最終テスト: 全因子非負で下界が合成され、strict > κ ≥ K_D なら
     (1+r)N+DH > K_D、ゆえに J_m>0。OK
   - 箱ロジック: 実行不可能箱の棄却、幅 1/10000 未満で ValueError、
   ゼロ除算なし（A_hi>0, b_lo<1, R_hi>0 が常に成立）。OK

## 注記（いずれも結論を変えない）

1. **"The proof of (14) therefore also gives Px D n_raw'(U_m+) ≤ K-PN"** は
   やや早合点。セグメント m 上での (14) の文字通りの証明は
   `n_j ≤ n_raw(v)` を点ごとに要求し、それは [c_{m-1},c_m] 上の単調性
   （未知）を要する。ただし v→c_{m-1}+ の極限を取れば
   `n_j → n_raw(t_j(c_{m-1})) ≤ N` が [s,c_{m-1}] 上の単調性（UNIFORM）のみで
   言えるので、結論は有効。極限論法で明示すれば完全。
2. **"r≥1 is immediate from ..."** は「r≥1 の場合は直ちに」の意と読めるが、
   文面だけでは「r≥1 が導かれる」とも読める。(1+r)²≥4 は r≥1 を使うので
   後者の読みは不可。表現の曖昧さのみ。

## 仮説として採用した外部依存（指示どおり UNIFORM を仮説とする）

- UNIFORM.md: 端点スロープ正 ⟹ [s,U_m] 上の単調性（ENDPOINT.md の補題経由）、
  A<9/5（B<9/5 かつ B≥A）、K≤κ=91/20。
- PREFIX_REDUCTION.md Thm 1(1) [PROVED]: 内部最小点の存在と strict activation。
- PROJECTION_AND_VARIATION.md (5)–(7) [PROVED]: J_m の公式。

## スコープ

本文も認めるとおり、これは最後のスイッチ（r=m-1）のみを制御し、
複数スイッチの和は扱わない。
