# UNIFORM / verify_uniform 独立レビュー（Astra 宛）

レビュー対象バージョン（2026-12-20 01:51 JST 時点、以後変更あれば再レビュー要）:

- `UNIFORM.md` md5 `335731f82153dc2f6ddb9cb9648008dc`
- `verify_uniform.py` md5 `fb6236223f19864fda4294faab036d54`

照合先: `../../prover/DIAGONAL_TELESCOPING.md`（§0–§3, Theorem 2–3, Cor 3.1）、`ENDPOINT.md`、`LOCAL_BARRIER.md`、`../../prover/PREFIX_REDUCTION.md` §1、`../../prover/UNIFIED_STATUS_AND_IMPOSSIBILITY.md`。

## 判定

**妥当。系数・区間界・端点帰納法・帰結のすべてを独立に検証し、反例・符号誤り・界の向きの誤りは見つからなかった。**  
`verify_uniform.py` は両パスとも PASS（`PASS 0 3565` / `PASS 1/200 5877`、box 数は UNIFORM.md の記述 3565 / 5877 と完全一致）。全比較が `Fraction` による厳密有理演算かつ厳密不等号 `< 2` であり、未解決 box は分割され続け、辺長 < 1/10000 で `ValueError`（fail-loud）になる構造も健全。主請求（$0<K\le\kappa=91/20$ の任意 active diagonal で全 raw 左端点 slope が正）は、解析的検証に加え、約 1400 個のランダム active diagonal（$K=\kappa$ ちょうど、$Ks=d$ 境界、極小 $s$、$a_j\approx1$、$k\le15$ を含む）で直接確認し、負の slope は 0（最小 slope ≈ 0.0083 > 0）。ordered strip 拡張も同様に確認（負 slope 0）。

留保（軽微）は末尾に列挙。特に (i) コード内コメント 2 箇所が誤解を招く（コード自体は正しい）、(ii) strip 節の「sum condition は automatic」という傍証の 1 ステップ（$n(U_i)\le K+1$）は未検証、(iii) 本レビュー中に対象ファイルが 01:34→01:35 に更新された経緯あり（レビュー対象は上記 md5 の版）。

## 独立に確認した導出

### 1. 記法と端点の恒等式（DIAGONAL_TELESCOPING.md §3 との照合）

- $r=s/x$, $\delta=d/x$、活性化 $Ks\ge d \iff \delta\le Kr$。第一セグメント $n=K-d/v$、および (12) と子項の非負性から $n\ge K-d/D$（$D=E/q$）— いずれも §2/§3 と一致。
- 端点 $v=c_i$（$2\le i\le k-2$、局所 $A=\sum_{l\le i}a_l=p_i$）での恒等式を厳密有理演算で確認：
  - $D(v)=x(r+A)$（= $E(c_i)/q = s+xp_i$）✓
  - $D(t_j(c_i))=xV$、$V=r+b_0+ah$、$h=P_i/P_j$ ✓（$t_j$ の $h$ 座標 $P_{j-1}-\rho_jP_i$ から $b=p_{j-1}+ah$ を厳密に導出）
  - $G_{ij}=x(1-h)$ ✓
- 子点での (14) から $p\,n'(t_j)\le[K(1-p)+p\delta/V]/(xV)$：$F(t_j)=q/p$（$t_j\in(U_j,c_j)$ 厳密内部）、$n(t_j)\ge K-\delta/V$ を使う導出を確認 ✓。

### 2. 界 (1) の導出

- Theorem 3 証明の微分恒等式 $P_{i-1}D^2n'=d+\mathrm{cov}-D\sum_j a_j^2P_{j-1}H_{ij}G_{ij}n'(t_j)$、$\mathrm{cov}\ge0$（$0=n_0\le n_1\le\cdots$、単調性と非負性のみ使用）✓。
- 負項$/d\le$ (1) の各ステップを確認：$H_{ij}=P_{i-1}/P_j\le1$、$1-p=1-P_{j-1}\le b_0$、$p\le1$ ✓。ランダム 400 seller で実際の負項$/d\le$(1) を数値確認（違反 0）。
- max-factor trick と重み和：$1-h\le\sum_{j<l\le i}a_l$、$\sum_j a_j(1-h_j)\le\sum_{j<l}a_ja_l=(A^2-\sum a_l^2)/2\le(A^2-a^2)/2$ ✓（数値確認違反 0）。

### 3. $B,t,u,h,C,R$ と活性化からの帰結

- $B=b_0+a-\log h\ge A$（$-\log h=\sum_{j<l\le i}-\log(1-a_l)\ge\sum a_l$）✓、$t=a/B$, $u=b_0/B$、$h=e^{-B(1-t-u)}$ は恒等式 ✓、$t+u\le1$ ✓、$Bt=a<1$ ✓、$b_0+ah\le B$（$\log h<0<a(1-h)$）✓。
- $C=\frac{e^{B(1-t)}}{1-Bt}-1=\frac{e^{b_0}P_{j-1}}{P_i}-1\le\frac1{P_i}-1$（$e^{b_0}P_{j-1}\le1$、すなわち $e^{p_{j-1}}\le\prod_{l<j}(1-a_l)^{-1}$）✓。$C\ge e^B-1>B$（$e^{-Bt}\ge1-Bt$）✓。
- 切り詰め $d\ge\sum_{l\le i}a_l(1/P_l-x)=(1/P_i-1)-Ax$ と $1/x=1+r$ から $\delta\ge(1+r)C-B$ ✓。
- 活性化 $\delta\le Kr$ との矛盾論法で $C<K\le\kappa$ ✓（$B\ge K$ と仮定すると $rC<Kr$ で矛盾）。$B<9/5$：次数 4 の Taylor 下界 $T_4(9/5)=87441/15000=5.8294>5.55=1+\kappa$ を厳密有理数で確認 ✓（よって $B\ge9/5$ なら $C\ge e^B-1>\kappa\ge K>C$ で矛盾）。
- $R=(C-B)/(B^2(\kappa-C))$、$r\ge B^2R$、$\delta\ge\kappa B^2R$、$K/\delta\le1/(B^2R)$ — すべて導出確認 ✓。

### 4. 界 (2) への置き換え

- $(r+B)/V$ と $(r+B)/V^2$ が $r$ について弱減少（$b_0+ah\le B$ より）✓。$r\to B^2R$ の置換で (1)$\le$(2) となる代数を段階ごとに確認 ✓（$V\to B(BR+u+th)$, $r+B\to B(1+BR)$）。ランダム 400 seller で (1)$\le$(2)$<1$ を数値確認（違反 0、観測最大 (2) ≈ 0.869）。

### 5. `verify_uniform.py` の監査（gap=0 パス）

- box 被覆 $[0,9/5]\times[0,1]^2$、最長辺分割、fail-loud 構造 ✓。棄却条件（$t_{lo}+u_{lo}>1$、$B_{lo}t_{lo}\ge1$、$c\ge\kappa$）はいずれも実際の点を含まないことを確認 ✓（実際の点は $t+u\le1$, $Bt=a<1$, $C<K\le\kappa$）。
- $e$（$n=8$ 打ち切り、下端点）：係数 $\sum_j t^j(1-t)^{n-j}/(n-j)!$ が $t\in[0,1]$ で弱増加であることを $\partial_t(1+C)=B^2te^{B(1-t)}/(1-Bt)^2$ の $B$ に関する係数非負性から確認 ✓。よって $e\le(C-B)/B^2$、$c=B_{lo}+B_{lo}^2e\le C$、$r_{code}=e/(\kappa-c)\le R$ ✓（3000 サンプルで数値検証、違反 0）。
- $h_{code}$：$l=B_{hi}(1-t_{lo}-u_{lo})$ における $e^{-l}$ の次数 9 Taylor 多項式。奇数次打ち切りは Lagrange 剰余が正なので厳密な下界 ✓。$h_{code}\le0$ で `ArithmeticError`（fail-loud）✓。補足の「次数 3＋4,5 項」も確認：$T_5(e^{-9/5})=0.127936>0$ ✓。
- near-zero テスト：$t/D^2\le1/(4BRh)$（AM-GM）、$u/D\le1$、$(1+BR)/R\le1/r_{code}+B_{hi}$ による上界として正当 ✓（解析的＋数値検証）。
- main テスト：$g(y,w)=(1+y)/(y+w)^j$ が $y\ge0$ で減少（$w\le1$, $j=1,2$）かつ $w$ で減少であることを確認 ✓。$y=BR$, $w$ に下端点、外側の正因子に上端点、$1-t^2$ に $1-t_{lo}^2$ — 文書の記述とコードが一致 ✓。
- 分枝の実測（計測用コピーで計数）：gap=0 は 3565 box、うち near-zero 受理 32、main 受理 1739、棄却 12、分割 1782。両テストとも本質的に使用されている。受理マージン最小は near-zero 0.0051、main 4.3e-05（厳密有理演算なので厳密性は保たれるが、(2) が 1 に近づく領域がある点に注意）。

### 6. ordered strip 拡張（gap=1/200 パス、ε=1/200）

- 仮定（ordered active、$Y_m\ge(1-\varepsilon)x$、$\sum a_l>1/(\kappa+1)$）のもとで、$A=\sum_{l\le m}a_l$（全体和）、$h=P_m/P_j$（全 summand で統一）として $B\ge A$ が仍成立 ✓。
- 4 つの表示式をすべて導出・数値確認：
  - $(1-v)/P_j\ge(1-\varepsilon)xh$（$v=c_i$ で $P_i\ge P_m$、$v=U_m$ で $P_{m-1}\ge P_m$）✓
  - $G_{ij}\le x(1-h+\varepsilon)$（$P_m-P_i(1-\varepsilon)\le\varepsilon P_i$ かつ $P_i\le P_j$）✓
  - $D(v)\le x(r+A+\varepsilon)$ ✓
  - $D(t_j(v))=1-Y_j+\sum_{l<j}a_lY_l+a_j(1-v)/P_j\ge x[r+(1-\varepsilon)(b_0+ah)]$ — 等式は §3 の $D_j+\xi'$ から厳密に導出 ✓
- $\delta$ の評価が仍有效（$Y_l\le x$ と全体和の切り詰め、$C\le1/P_m-1$）✓。重み和 $\le(B^2-a^2)/2+\varepsilon B$ ✓。
- strip 版 (2) の置き換え（$1-t^2\to1-t^2+2\varepsilon/B$、$1+BR\to1+BR+\varepsilon/B$、$u+th\to(1-\varepsilon)(u+th)$）を導出確認 ✓。「decreasing-ratio argument still applies」も確認：$G(y,B,w')=\frac{1+y+\varepsilon/B}{(y+w')^2}$ は $y$, $B$, $w'$ の各々について別々に減少 ✓（コードが $y_{lo}=B_{lo}r_{code}$ と $\varepsilon/B_{lo}$ を独立に扱うのはこのために正当）。
- コード側：`B<=1/(K+1)` の棄却は sum condition（$B\ge A>1/(\kappa+1)$）のもとで正当 ✓、`not b` の分割は `extra=ε/B_lo` の零除算回避として正当 ✓、`extra` は上向き丸め ✓。gap main bound を実際の strip 点 107 点で数値検証（違反 0）。実行結果 `PASS 1/200 5877`、UNIFORM.md の box 数記述と一致 ✓。strip 上の端点 slope 直接確認でも負 0。

### 7. 端点に関する帰納法と帰結

- 端点の網羅性：diagonal 上の定義域は $[s,U_{k-1}]=[s,c_{k-2}]$、端点は $c_1$（第一セグメント、slope $d/v^2>0$）と $c_2,\dots,c_{k-2}$（界 (1)-(2)）で全覆 ✓。$k=2$ は単点（テストなし）、$k=3$ は第一セグメントのみ ✓。
- 閉じ方：ENDPOINT.md の Lemma（$(E^2n')'=EH''<0$ の機構）により全端点左微分 $>0$ なら各セグメントで狭義増加、(14) は各ステップ後に Theorem 3 の証明（単調性のみ使用）で従う — UNIFORM.md の帰納法の記述と整合 ✓。
- 帰結チェーン（$k\ge8$）：benchmark decrease $K_D^{(k)}<K_D^{(k-1)}$（PREFIX_REDUCTION.md §1 Theorem 1(2)、`[PROVED]`、達成と厳密活性化は同 Theorem 1(1)）＋ $k=8$ 有理 witness の odds enclosure $[45436146362329341/10^{16},\,45436146362329342/10^{16})$ が $4.5436...<4.55=91/20$ であることを厳密有理数比較で確認 ✓（UNIFIED_STATUS_AND_IMPOSSIBILITY.md の表、`verify_witnesses_k8_9_10.py` による検証済みとされている）。よって $k\ge8$ の任意 minimizing diagonal で $K=K_D^{(k)}<\kappa$ となり本結果が適用される ✓。正の端点 slope → strict raw increase ＋ strict activation → LOCAL_BARRIER.md の条件 (A)（telescoping）→ bypass 除外／近傍排除、という連鎖も ENDPOINT.md・LOCAL_BARRIER.md の記述と整合 ✓。

### 8. 数値による独立確認（再現スクリプトはセッション scratch 直下）

- `review_uniform_independent.py`：直接端点 slope（500 diagonal）、(1)→(2) チェーン全段（400 diagonal、違反 0）、コードの box 界の妥当性（3000 点、違反 0）、strip（違反 0）。
- `review_uniform_edge.py`：敵対的 edge case（$K=\kappa$ ちょうど、$Ks=d$ 境界、極小 $s$、$a_j\in[0.9,0.999]$、$k\le15$）894 端点で負 slope 0（最小 0.00825）、strip 43 端点で負 0、コードの 2 テストの上界妥当性 84 点で違反 0。
- `review_instrument.py`：検証器のコピーに計測を入れ分枝別箱数・マージンを記録（上記 §5・§6 の数値）、gap main bound を実際の strip 点 107 点で検証（違反 0）。
- 注：初期バージョンのチェッカー自身に $E/q$ と $E$ の取り違え、および $K$ 定数のシャドーイングという 2 つのバグがあり、修正後に全チェックが通った（レビュー対象のコード側の問題ではない）。

## 留保（軽微）

1. **コード内コメント 2 箇所が誤解を招く**（コード自体は正しい）：`# C >= exp(B*(1-T))/(1-B*T)-1` および `# (C-B)/B^2 >= sum ... T^j (1-T)^(n-j)/(n-j)!` は上端点 $T$ と書くが、コードは下端点 `t` を使う（係数が $t$ について弱増加なので下端点が下界を与える、というのが正しい理由）。また `# r_actual >= B^2*r` は真だが、テストの正当性が実際に依拠するのは $r_{code}\le R$（$R$ の下界）である。将来の監査のためにコメント修正を推奨。
2. **strip 節の傍証が 1 ステップ未検証**：「sum condition は automatic … since $1<S\le(K+1)\sum f_i(1-c_i)\le(\kappa+1)\sum a_i$」のうち $S\le(K+1)\sum f_i(1-c_i)$（すなわち $n(U_i)\le K+1$）の導出を本レビューでは確認できなかった。これは strip 定理の仮定そのもの（明示的に置かれている）には影響しない動機付けの注記だが、根拠の補完または引用明示を推奨。
3. **受理マージンが非常に小さい箇所がある**（gap=0 main で 4.3e-05、gap main で 7.2e-06）。厳密有理演算＋厳密不等号なので現状は健全だが、(2) が 1 に近づくパラメータ領域が存在するため、将来界を弱める変更は認証を破壊しうる。
4. **外部依存は再証明していない**：PREFIX_REDUCTION.md §1（benchmark decrease・達成・厳密活性化）、$k=8,9,10$ witness の検証スクリプト、ENDPOINT.md の Lemma、LOCAL_BARRIER.md 本体は、整合性と（witness odds $<4.55$ の）厳密不等式のみ確認し、それら文書自体は再証明していない。
5. **生きた文書である点**：レビュー期間中（01:34→01:35 JST）に UNIFORM.md・verify_uniform.py・ENDPOINT.md・LOCAL_BARRIER.md が更新された。本レビューは上記 md5 の版に対するものであり、以降の変更があれば再レビューが必要。
6. strip 節末尾の「ordered canonical high score equals the raw one」は、ordered cone 版の Theorem 2(2) 的同一視に依存する（ENDPOINT.md の Lemma が単調性の半分を与える）。diagonal 定理の ordered cone への拡張として整合的だが、独立には再導出していない。

## 再現方法

```
cd …/unified-k/wave3/teamB_localization
python3 -B verify_uniform.py        # PASS 0 3565 / PASS 1/200 5877 を確認
```

独立チェッカー（セッション scratch 直下、repo 外）：
`review_uniform_independent.py`, `review_uniform_edge.py`, `review_instrument.py`（`review_debug.py` はデバッグ用）。いずれも `python3 -B <file>` で再実行可能。
