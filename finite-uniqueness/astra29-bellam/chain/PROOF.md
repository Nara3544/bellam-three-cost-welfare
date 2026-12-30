# 定理56–57　領域全体に共通な二段の上限と、五変数の消去法

[先行課題 (E)](../../noon25-economics/PROOF.md) の主要部 \(\widehat T\) を扱う。これは [一括証明](../single/PROOF.md) とは別の問題である。ここで与えるのは、広い領域での**二段の相互作用の上限**と、全方向の正定値性のための**十分条件**である。十分条件が領域全体で成立することまでは、この二つの定理からは出ない。

## 1　前提

\(r=e^{\lambda_0}-1,\ a_i=1-e^{-\ell_i},\ q_i=r+\sum_{j\le i}a_j,\ Q=q_m,\ A=Q-r,\ L=\sum_i\ell_i,\ C=(1+r)e^L,\ d=C-1-Q\) とする。対象は
\[
 \begin{gathered}
 .018\le r\le41/128,\quad \max(.35,.315+.5r,.27+.73r)\le A,\qquad
 0\le a_1\le\cdots\le a_m\le.31,\\
 L\le1.1,\qquad L-A\le.074,\quad d\le4.36r,\qquad 4.03\le K\le4.36 .
 \end{gathered}                                                        \tag{S0}
\]
\(\widehat T\) は [木の2世代までの和](../wide/FORMULAS.md) である。領域条件を課した点で、対数座標の直線に沿って2階微分する。必要なら長さ0の連続部分の速度 \(\xi\) を先頭に追加できる。全ての速度の符号は任意。

[二階変分の分解](SPLIT.md) で
\[
 \widehat T''=\mathcal B + 2d\sum_{i<j}a_i a_j z_i^{\mathsf T}U_{ij} z_j
\]
とした。ここで \(z_i=(w_i-a_i\eta_{i-1}/q_{i-1},a_i\eta_{i-1}/q_{i-1})^{\mathsf T}\)、
\(\eta_i=\dot q_i,\ w_i=\eta_i-\eta_{i-1}\)。\(\mathcal B\) は [式 (S7)](SPLIT.md) の最初の二行を正確に残したもの。特に \(K\) の係数には複数段の相互作用を含めて不等式を一切使わない。

## 2　核と二次形式の評価

**定理56。** 全ての (S0) の各 \(i<j\) で
\[
 W_i=\operatorname{diag}\left(1+\frac3{16q_i},\,1\right),\qquad
 \left\|q_i q_j W_i^{-1}U_{ij} W_j^{-1}\right\|_{\rm op}<\frac{11}2.       \tag{S12}
\]
ノルムは通常のユークリッド長で測る。特に任意の \(z_i\) に対し
\[
 \left|2d\sum_{i<j}a_i a_j z_i^{\mathsf T}U_{ij}z_j\right|
 \le\sum_i z_i^{\mathsf T}J_i^{\rm loss}z_i,\qquad
 J_i^{\rm loss}=\frac{11}2d\left(\frac{a_i}{q_i}\right)^2
         \left(\frac{\log(Q/r)}{\log(q_i/q_{i-1})}-1\right)W_i^2 .         \tag{S13}
\]
幅0では該当する損失を0とする。

(S12) の証明は [六つの変数の検査](KERNEL.md) にある。左側の履歴を極の位置と質量で、右側の履歴を観測位置と質量で代表させ、二つの質量は端だけを見る。間の段の個数も未知のままでよい。通常版は [366,341箱の受理と14,302箱の除外](../logs/chain_check.txt)。ノルムの二乗の上界は全受理箱で [30.249998未満](../logs/chain_kernel.txt) となった。

(S13) では \(t_i=(a_i/q_i)|W_i z_i|,\ \pi_i=\log(q_i/q_{i-1})\) とおく。正の幅だけを考えれば
\[
 2\sum_{i<j}t_it_j=\left(\sum_i t_i\right)^2-\sum_i t_i^2
 \le\sum_i\left(\frac{\sum_j\pi_j}{\pi_i}-1\right)t_i^2.
\]
\(\sum_j\pi_j=\log(Q/r)\) だから (S12) より従う。損失に有理の上界だけを使うには分子を上限に替え、
\(\pi_i\ge 2a_i/(2q_{i-1}+a_i)\) を使えばよい。

## 3　五変数で保存できる十分条件

**定理57。** 全ての幅が正のとき、(S13) の右辺を \(\mathcal B\) から引いた下界を \(\mathcal B_-\) とする。指定した \(\mu\ge0\) について
\[
 \mathcal B_- - \mu(\rho^2+\epsilon^2+\textstyle\sum_i w_i^2)>0            \tag{S14}
\]
が \((\rho,\xi,v_1,\ldots,v_m)\ne0\) の全てで成り立つかどうかは、以下の \(m+2\) 個のピボットが全て正であることと同値である。段をまたいで保持する対称行列は最大5次、更新途中は最大6次で済む。より大きい損失を使っても、その損失を使った (S14) との同値が保たれる。判定が通れば \(\widehat T''>\mu(\rho^2+\epsilon^2+\sum_i w_i^2)\) が元の全方向で成立する。この最後の含意に逆は主張しない。

**証明。** (S1) の記号を使う。\(\alpha_i=a_i/(1-a_i)\) とおく。\(\rho,\epsilon,l_*,\eta_1,\ldots,\eta_{m-1}\) は独立な座標である。実際、\(\eta_m=\epsilon,\ l_m=l_*\) とし
\[
 l_{i-1}=l_i-\alpha_i(\eta_i-\eta_{i-1})
\]
で \(i=m,\ldots,2\) を戻せば \(\eta_0=\eta_1-l_1/\alpha_1,\ \xi=\eta_0-\rho\) まで復元できる。

* 最初は \((\rho,\epsilon,l_*,l_1,\eta_1)\) について \(\eta_0=\eta_1-l_1/\alpha_1,\ l_0=0\) とし、第1段の寄与を書く。段ごとの寄与とは (S7) の \(D_i\) と第二行から、指定した損失と \(\mu w_i^2\) を引いたものである。
* 第 \(i\) 段では、前段の行列を \((\rho,\epsilon,l_*,l_i,\eta_i,\eta_{i-1})\) の6変数に引き戻す。上の式で \(l_{i-1}\) を置き換えればよい。第 \(i\) 段の寄与を加え、\(\eta_{i-1}\) の係数をピボットとしてこの1変数を消す。値が正なら平方完成により残りは5変数の二次形式である。
* 最後に \(l_m=l_*,\eta_m=\epsilon\) とし、(S7) 冒頭の両端と総量の二次形式から \(\mu(\rho^2+\epsilon^2)\) を引いて加える。残る \(l_*,\epsilon,\rho\) の順に同じ消去を行う。

消去した変数は後の式に現れない。各段のピボットは最初から全てを独立な座標で書いた行列の消去と一致する。従ってあるピボットが非正ならその変数に続く独立座標を全て0にし、先行変数を平方が消えるように選べば (S14) は成立しない。逆は正の平方の和より明らか。

幅0が先頭にある場合、その総速度を \(\xi\) に移し、正幅だけで上の判定をすればよい。このとき別途、幅0の各段の \(D_{i,xx}\) が \(\mu\) より大きいことを確認する。実際 (S7) でその段に \(y_i=0\)、損失も混合項も0、後続項の \(\eta\) には総速度だけが入る。幅0の \(D_{i,xx}\) は各段共通であり、正性だけなら、0幅二つに速度 \(1,-1\) を入れた [定理41](../wide/PROOF.md) の第2の場合からも従う。

この消去法は係数を与えた後の判定の計算量を述べたもの。全ての係数を線形時間で生成できることは主張しない。実装 [band.py](band.py) は有理上限による損失と [normal.py](normal.py) の with_cross=False を使う。これにより \(U_{ij}\) の作成は不要になる。

## 4　検算と再現

[有理数の試験](test.py) は (S7) の極化に加え、(S0) の9列と \(K\) の両端、計18例で (S14) を \(\mu=1/10\) で検査する。対数上限は \(z=(t-1)/(t+1),\ t\ge1\) に対して
\[
 \log t=2\sum_{j=0}^{63}\frac{z^{2j+1}}{2j+1}
    +\left[0,\frac{2z^{129}}{129(1-z^2)}\right]
\]
の上端を用いる。総対数についてはさらに \(1/256\) 刻みで切り上げた。全行列を別に作った場合と [154個のピボットが有理数として一致](../logs/chain_test.txt) した。全て正であるが、有限の検算から連続な (S0) 全体の正定値性は出ない。課題 (E) の残差の項も (S12) には含めていない。

親の astra29-bellam で次を実行する。

    python3 -B chain/test.py
    python3 -B chain/run.py
    python3 -B chain/check.py
    for mode in mp san dyadic
    do
        python3 -B chain/run.py "$mode"
    done
    python3 -B chain/check.py logs/mp

[別処理系](../logs/mp/chain_check.txt)、[整数の端点検査](../logs/dyadic/chain_kernel.txt)、[サニタイザ](../logs/chain_kernel_san.txt) は共通の式を使う。[512組の実装検査](../logs/chain_sample.txt) では (W1) の未整理の微分を使い、[実際の C++ 関数](sample.cpp) の出力と [独立の有理計算](sample.py) を比較する。
