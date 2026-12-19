# ENDPOINT / LOCAL_BARRIER 独立レビュー

## 判定

**条件付きで妥当。核心の数式に反例・符号誤りは見つからなかった。**  
ENDPOINT の端点微分基準、費用点での連続性と新規開区間の jump、LOCAL_BARRIER の ordered cone 上の連続性と bypass 上界は、prover の定義と整合する。ただし、LOCAL_BARRIER の「full neighborhood」「all unordered sellers」を **ordered を含む任意 seller への単独定理**と読むことはできない。bypass を持つ非 ordered seller に限定し、ordered side は ENDPOINT の厳しい端点・suffix 微分仮定と組み合わせる必要がある。

## 独立に確認した導出

### 1. 記法・連続性・端点微分

prover の定義より `f_i=q a_i/P_i`、`F_i=q/P_i`、`rho_i=f_i/F_{i-1}=a_i/(1-a_i)` である。ordered cone では
`c_{i-1} <= U_i < c_i` で、`U_i` は狭義単調増加である。開セグメントに含まれる各 `j` について `t_j(v)` は `U_j<t_j(v)<c_j` かつ `t_j(v)>s` を満たすので、再帰呼び出しは以前の単一セグメント内部に留まる。費用点では新しく入る項の係数 `(v-c_j)` が零なので、raw value は左右で一致する。

`H=E n` と置き、セグメント上で `E` が affine であることを使うと、文書の式は次で再現できた。

    H'' = Sum_j f_j [-2 rho_j n'(t_j) + rho_j^2 (v-c_j) n''(t_j)],
    (E^2 n')' = E H'',
    n'' = (H'' - 2 E' n')/E.

第一セグメントは `n=K-d/v`、`n'=d/v^2>0`、`n''=-2d/v^3<0` である。以降は帰納法で `H''<0`、したがって右端点の左微分が非負なら内部で `n'>0` かつ `n''<0` となる。逆に raw が非減少なら右端点の左差分商から左微分は非負である。よって端点基準の十分性・必要性、零の端点微分を含めて狭義増加・狭義凹となる主張、および `K` についての affine 性は正当である。

### 2. 新規開区間の jump

費用点 `b=c_r` で左右の raw formula を直接微分すると、値は連続で、次が厳密に成り立つ。

    E'_+ - E'_- = f_r,
    H'_+ - H'_- = f_r (K+n(b)),
    n'_+ - n'_- = K f_r/E(b).

ENDPOINT の top opening `r=m-1` はこの式の特別場合で、記載の `K f_{m-1}/E(c_{m-1})` は正しい。新区間の右端点微分も、gap `U_m-c_{m-1}` を 0 に近づける極限で上の右微分に収束するので、十分小さな box では正である。ただし「左端が正だから右端も正」だけでは論理が飛ぶため、この **gap→0 の一様な極限**を明示するべきである（反例は見つからなかった）。

### 3. ENDPOINT の alternative

対角ではテスト点が `c_i=U_{i+1}` である。左微分が負なら、十分左の raw value は `n_raw(c_i)` より厳密に大きい。canonical envelope は raw を支配し非減少なので、対応する root child で厳密な支配が生じる。対角の telescoping は最小点で `S_raw=1` を与え、全ての `z_i>0` であるから `S_canon>1` が従う。finite-support/THEOREM.md の high test 反例構成が適用でき、low test が先に失敗する場合の扱いも整合する。全テスト非負なら strict activation と telescoping から (A) が出る点も正しい。

### 4. LOCAL_BARRIER の連続性と bypass jump

ordered cone では high profit の順序と adverse tie から `theta_i(1)=U_i` である。strict activation `ell=d/K<s<=U_i` により active set は局所で全 rank に固定され、`h=U_m` も連続である。したがって TREE_DILUTION の scan、`r`、floor、screen bound に active-set の不連続性は入らない。proper D で捨てる `(1-g)Sum f_j E d_j` の厳密正性と、D=all positive ranks での branch maximum の厳密な損失も、符号を含めて矛盾しなかった。

bypass については、`R in I_j(1)` を与える最適 bid の受理確率は高々 `F_{j-1}` で、`c_j` との最適性比較から

    theta_j(1) <= max(0, 1-qY_j/F_{j-1})

が得られる。`Y_i<Y_{i+1}` なら、受理確率 `F_i` の bid は `c_{i+1}` によって厳密に支配されるので、`i+1` を miss する最適 bid の受理確率は高々 `F_{i-1}` である。したがって

    theta_{i+1}(1) <= max(0, 1-qY_{i+1}/F_{i-1}) -> U_i.

他の項には一般の上界 `->U_j` を使い、単調性と一様連続性を適用すれば、記載どおり

    limsup S <= 1-z_{i+1}[n(U_{i+1})-n(U_i)]

となる。添字と `F_{i-1}`、gap の符号は正しい。

## 留保（適用範囲と証明の明示化）

1. **`unordered` の意味。** 上の bypass 証明が排除するのは、収束列が固定 index の `Y_i<Y_{i+1}` を持つ非 ordered seller である。ordered 列では一般上界だけから `limsup S<=1` しか出ず、`S>1` が 1 に近づきながら続く可能性を (A) だけでは排除できない。ordered side には ENDPOINT の strict endpoint slopes と positive suffix derivatives が必要である。この組合せを明記しないと LOCAL_BARRIER 単独の全 seller 主張は過大である。
2. **Envelope iteration の同定。** `n(t)=0 (t<=0)` の零拡張、近零での負の score のクリップ、`m+1` 回の有限深度が canonical envelope の fixed point と一致することをもう一段明示するとよい。小さな closed box と `b<1` を取れば、`v<=b` で positive-cost profit の厳密順序が一様に保たれ、adjacent cutoff と running maximum による共同連続性の筋道は成立する。
3. **正規化の範囲。** ここで確認した high violation は PREFIX_REDUCTION で正規化した `v=1` の `S>1` である。未正規化の任意 `H>c_m` まで同じ局所主張を広げるなら、スケーリング後も seller が同じ近傍に留まることの別証明が要る。

## 再現・数値サニティ（証明の代替ではない）
- Python 3.12.13 `-B verify_endpoint.py`: PASS。
- Python 3.12.13 `-B verify_dilution.py`: PASS（158 tree/subset bounds）。
- Python 3.12.13 `-B ../../prover/verify_identities.py`: ALL 9 PASS。
- 別実装の厳密 `Fraction` 検査: ランダム 100 seller で左右値と jump identity、278 端点で左微分、265 セグメントで正の内部微分・負の二階微分、1500 の極端な ordered active seller で localization を確認。
- 厳密 adverse `theta` による任意 seller fuzz: 一般上界 5988 index、bypass 改善上界 3660 index が全て一致。ordered-side `R_i` 微分も 75 方向で adjoint と有限差分が一致した。

## Astra への結論

核心の endpoint / opening / bypass の式は採用してよい。ただし **LOCAL_BARRIER を ordered を含む任意 seller への単独証明として引用せず**、ENDPOINT の ordered-side 仮定と組合せること。新区間の右端点極限と envelope iteration の fixed-point 同定は、証明文に明示することを推奨する。
