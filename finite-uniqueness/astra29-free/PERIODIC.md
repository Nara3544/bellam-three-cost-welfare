# 買い手の点数がちょうど整数冪に比例する場合

[POLYNOMIAL](POLYNOMIAL.md) の記号を使う。整数 $s\ge2$ を固定し、$m\to\infty,\ N/m^s\to\alpha\in(0,\infty)$ とする。以下では (P25) の配置問題を解いて (P11),(P12) を示す。$s=1$ の比例領域は局所問題が異なり [TWO-SIDED](TWO-SIDED.md) による。

## 1. 一次元の周期分布の関数

$[0,1]$ 上の確率測度を $\mu$ とし、各整数 $i=0,\ldots,R-1$ に対して $i$ だけ平行移動したものを足して $\mu_R$ とする。$P\ge0,\ \lambda>0$ に対し
$$
 \begin{aligned}
 \psi_R(P,\mu,\lambda)&=\frac1R
   \min_Y\left[P\int_{[0,R]}(y-\lfloor y\rfloor_Y)d\mu_R(y)
                          +\lambda |Y\cap[0,R)|\right],\\
 \psi(P,\mu,\lambda)&=\lim_{R\to\infty}\psi_R(P,\mu,\lambda)
 \end{aligned}\tag{P26}
$$
を定める。$Y$ は 0 と $R$ を含む有限集合。$R$ の点自体は課金しない。$\mu$ は端点に原子を持てる。最小値は存在する。整数位置だけの試行で候補個数を有界にでき、個数を固定して点を順序付きで動かせば、各固定 $y$ で $y-\lfloor y\rfloor_Y$ は下半連続である。重なった点は一つにできる。

**明示的な誤差。** 全ての $R\ge1$ で
$$
  \psi_R-\lambda/R\ \le\ \psi\ \le\ \psi_R. \tag{P27}
$$
実際 $R\psi_R$ は連結で劣加法的である。$\psi$ は下限として存在する。$R$ の整数倍の長い区間に、各 $R$ の区切りごとに点を挿入すれば距離は増えない。追加個数による支出は単位長さ当たり $\lambda/R$ 以下である。これで (P27) となる。さらに各 $Y$ の点を左の $1/L$ 格子に丸めると点数を増やさず、$\psi_R$ に対する追加費用は高々 $P/L$。従って有限の格子の最小化による上下限の幅は
$$
                   \lambda/R+P/L
$$
以下になる。有限格子では $u$ から $v$ への隣接点の費用を $\lambda+P\int_{[u,v)}(y-u)d\mu_R(y)$ とする最短路でよい。$R$ での原子は費用 0 である。

$\psi$ は $\lambda$ に関して非減少凹、$\psi(P,\mu,0)=0$ と連続に延長できる。$\lambda>0$ で $P$ と $\mu$ の全変動距離について連続である。固定 $R$ の関数は距離が $R$ 以下なので積分部分が一様連続で、(P27) はコンパクトな価格範囲で一様である。$\sqrt P$ に対する一様な評価は §4 に示す。

## 2. 係数を決める一つの価格

(P14) の $P_s,\theta_s$、(P22) の $\mu_{x_s}^{(s)}$ によって
$$
 \begin{aligned}
 \Phi_s(\lambda)&=\int_{\mathcal X_s}
      \psi(P_s(\mathbf x),\mu_{x_s}^{(s)},\lambda)d\theta_s(\mathbf x),\\
 H_s(\alpha)&=
   \frac1{D_*}\max_{\lambda>0}
        [\Phi_s(\lambda)-\lambda\alpha].
 \end{aligned}\tag{P28}
$$
とする。第 2 式で $\lambda>0$ が一つの補助価格である。それぞれの $s$ で、最大化価格は正で有限でただ一つとなる。$H_s$ は正、狭義減少、狭義凸、連続微分可能である。

まず、$P>0$ のとき $\psi(P,\mu,\lambda)=P\psi(1,\mu,\lambda/P)$。固定した $\mu$ の凹関数 $\psi(1,\mu,\cdot)$ は可算個を除いて微分できる。$x_2,\ldots,x_s$ を固定して $x_1$ を動かすと $\mu$ は変わらず $P_s$ は非定数の実解析関数である。実際、$x_1\uparrow x_2$ で 0 に向かい内部で正、$\Lambda$ は (64) から実解析的。従って任意の固定 $\lambda>0$ で、積分内の関数はほとんど全ての $\mathbf x$ で微分可能である。正の価格近傍で傾きは一様有界なので $\Phi_s$ は微分可能。凹性によって導関数は連続である。

さらに $\Phi_s$ は狭義凹である。§4 の高価格での漸近式により、各 $\mu$ で $\psi(1,\mu,t)$ は任意の終端半直線上で一次式と一致しない。もし $\Phi_s$ が正の長さの区間 $[\lambda_1,\lambda_2]\subset(0,\infty)$ で一次式なら、両端と中点での凹性の等号により、ほとんど全ての $\mathbf x$ で $\psi(1,\mu,\cdot)$ が $[\lambda_1/P_s,\lambda_2/P_s]$ 上で一次式となる。連続性から実際には全ての内部点でそうなる。$x_1\uparrow x_2$ のとき $P_s$ は小さい正数を全て通るから、このような重なる区間により終端半直線で一次式となり矛盾する。

§4 で $\Phi_s(\lambda)$ が 0 と無限大の両端で、それぞれ正の定数倍の $\sqrt\lambda$ に漸近することを示す。これにより任意の $\alpha>0$ で $\Phi_s-\lambda\alpha$ は正の内部最大値を持ち、最大化価格 $\lambda(\alpha)$ は $\Phi_s'(\lambda)=\alpha$ の唯一解である。$\lambda(\alpha)$ は連続かつ狭義減少であり、$H_s'(\alpha)=-\lambda(\alpha)/D_*$。これで諸性質を得る。

## 3. 周期分布が元の問題の上下限に同時に現れる

(P25) の閉単体を $\mathcal X_s^\delta$ と書く。$R$ を正の固定整数とする。$i_1,\ldots,i_{s-1}$ の各列で $i_s$ が連続する区間を取り、物理的に並ぶ順序で $R$ 個ずつのまとまりに分ける。偶奇によって並びの方向が違っても、全区間に同じ (P22) の向きを使える。両端に余る区間は $o(m^s)$ 個である。実際、閉単体での $i_s$ の範囲は整数区間、良くない添字は $o(m)$ 個である。従って途切れる連続列は $o(m^s)$ 本であり、各列の余りは $R$ 未満。

各まとまりの両端にいったん点を加える。下限では追加個数は $O(m^s/R)$ 以下である。各費用区間 $I_{\mathbf i}$ をそれぞれ長さ 1 にする連続な区分一次の増加写像で、まとまりを $[0,R]$ に移す。この写像を使えば、**原子が点をまたいでしまう誤差はない**。$R$ が固定なら、まとまりの全ての $\mathbf x$ は互いに $o(1)$ の距離にある。間隔と全質量の主項は共通の $\mathbf x$ で計算でき、$\mu_{x_s}^{(s)}$ は全変動で連続である。(P21),(P25) から、まとまりでの費用を $m^{2s}$ 倍し、使用点数（右端を除く）を $\lambda$ 倍して加えたものの最小値は
$$
                  R\psi_R(P_s(\mathbf x),\mu_{x_s}^{(s)},\lambda)+o(1).
$$
長さのずれは $R$ 固定で距離の一様な $o(1)$ のずれである。費用項の誤差は点数に依存しない。

**下限。** まとまりの一部に入っていない点も個数に含めてよい。価格を課すとき、各まとまりの左端だけを数え右端は数えない。従って境界で数が二重になることはない。(P25) に対し、$m\to\infty$ で Riemann 和を取り
$$
 \liminf m^s De \ge
 \int_{\mathcal X_s^\delta}
           \psi_R(P_s,\mu_{x_s}^{(s)},\lambda)d\theta_s
 -\lambda\left(\alpha+\alpha/H_1+O(1/R)\right)-O(\eta/\alpha).
$$
ここで $H_1,\eta$ は [POLYNOMIAL §6](POLYNOMIAL.md) の補助格子と左移動の定数である。$R\to\infty,\ \delta,\eta\downarrow0,\ H_1\to\infty$ とし (P27) を使えば (P28) の下限となる。

**上限。** $\alpha'<\alpha$ を正に取り、$\lambda=\lambda(\alpha')$ とする。売り手は厳密な最適階段を使う。全てのまとまりで価格を含む費用を独立に最小化する。$m^{2s}$ 倍の理想的な距離費用と価格倍の個数の和を全て足し、$m^s$ で割った値を $\Phi_{m,R,\delta}$ とする。任意の固定した正の価格 $\ell$ で
$$
 \lim_{\delta\downarrow0}\lim_{R\to\infty}\lim_{m\to\infty}
              \Phi_{m,R,\delta}(\ell)=\Phi_s(\ell).
$$
これは先のまとまりごとの式と同じ Riemann 和、(P27) による。$n$ を最小化に使った点数の合計とする。$0<h<\lambda$ に対し
$$
 \frac{\Phi_{m,R,\delta}(\lambda+h)-\Phi_{m,R,\delta}(\lambda)}h
 \ \le\ \frac n{m^s}\ \le\
 \frac{\Phi_{m,R,\delta}(\lambda)-\Phi_{m,R,\delta}(\lambda-h)}h .
$$
従って同じ順の極限の後 $h\downarrow0$ とすれば、$n/m^s$ の上極限と下極限は共に $\alpha'$ である。これは有限の問題で最小化の個数に同点があっても成立する。

各まとまりで右端の点を実際に使う必要があれば、その分も追加する。合計 $O(m^s/R)$ 個以下なので上記の個数の極限に影響しない。残った費用区間の $o(m^s)$ 個は補助格子で扱える。$H_1$ を十分大きくして $\alpha/H_1<(\alpha-\alpha')/3$ としておく。上の順で $\delta$ を小さく、$R$ を大きく、その後 $m$ を十分大きく選べば、未計上の補助点、浅い経路の点、根の点を入れても $N$ 点以内でよい。(P25) の上限により、微小量を順に消して
$$
 \limsup m^s De\le\Phi_s(\lambda)-\lambda\alpha'.
$$
実際、格子に任せた閉単体の外の誤差は $O_s((H_1+\eta)\delta/\alpha)$ なので $H_1$ を固定したまま消せる。最後に $\alpha'\uparrow\alpha$。$D\to D_*$ だから (P11) が成立する。

## 4. 高価格と低価格の極限

高価格のとき、$\mu_R$ を $[0,R]$ の長さ測度に取り替えた差は、各候補で高々 $2P$ である。実際、$y-\lfloor y\rfloor_Y$ の単位区間内の振幅を足すと全変動 $2R$ 以下。原子が単位区間の端点にあっても、各平行移動の確率はその閉区間内だけを使う。長さ測度なら $n$ 等分で単位長さ当たり $PR/(2n)+\lambda n/R$ となる。$R\to\infty$ で最小値は $\sqrt{2P\lambda}$。従って
$$
 |\psi(P,\mu,\lambda)-\sqrt{2P\lambda}|\le2P. \tag{P29}
$$

低価格のときは、(P27) を $R=1$ で使えば誤差は高々 $\lambda$。両端に点があるので 0 または 1 の原子は費用 0。残りは一方向の連続密度であり、$n$ 点での距離費用の最小値は $J(x_s)^2/(2n)+o(1/n)$。これは [POLYNOMIAL §8](POLYNOMIAL.md) の一つの区間だけで示した二乗和の議論である。$J>0$ なら $\lambda\downarrow0$ で最小化の個数は無限大に向かい、$P J^2/(2n)+\lambda n$ の最小化と比較できる。$P=0$ または $J=0$ の場合も含めて
$$
 \psi(P,\mu_{x_s}^{(s)},\lambda)
            =\sqrt{2P\lambda}\,J(x_s)+o(\sqrt\lambda).
$$
等間隔の試行から常に $\psi\le2\sqrt{P\lambda}+\lambda$、$P$ は有界である。従って (P13),(P14) により
$$
 \begin{aligned}
 \Phi_s(\lambda)&\sim\sqrt{2\lambda}\,Z_s&&(\lambda\downarrow0),\\
 \Phi_s(\lambda)&\sim\sqrt{2\lambda}\,Z_{s-1}&&(\lambda\to\infty).
 \end{aligned}
$$
$\Phi_s$ は正の範囲で狭義凹かつ微分可能なので割線による両側評価から、各極限で $\Phi_s'(\lambda)\sim\Phi_s(\lambda)/(2\lambda)$。具体的には $\lambda(1\pm h)$ との差商で挟み、最後に $h\downarrow0$ とする。$\Phi_s'(\lambda)=\alpha$ を代入すると (P12) を得る。これで §2 の残る仮定も全て満たした。

## 5. 最適な買い手の個数の分布

(P11) の先頭係数に一致する任意の列を考える。尺度は (M1) と同じとし、$\lambda=\lambda(\alpha)$ とする。すると価値の個数を $N$ で割った分布の極限は
$$
 \frac1\alpha\,(\mathbf x\mapsto x_1)_\#
   \left(\partial_\lambda\psi(P_s(\mathbf x),\mu_{x_s}^{(s)},\lambda)
                                   d\theta_s(\mathbf x)\right). \tag{P30}
$$
(P10) では対応する式は
$$
 \frac1{Z_s}\,(\mathbf x\mapsto x_1)_\#
   \left(\sqrt{P_s(\mathbf x)}J(x_s)\,d\theta_s(\mathbf x)\right).
 \tag{P31}
$$
特にどちらも $N-o(N)$ 個を用いる必要がある。

証明する。不利な処理でよい。もし最低費用が正の場合、全ての費用からその額を引き、買い手価値も同額だけ引いて 0 で切る操作で達成精度は悪くならない。正の最低費用の尺度上の大きさは $O(1/N)$ である。実際、この操作で損失は一定、最善厚生はその額だけ減り、損失率は正の下限を持つ。新しい組で $N-o(N)$ 個を必要とするなら、0 への集約で失った元の個数は $o(N)$ である。従って元の組も同じ結論を持つ。尺度は例えば $D=D_*$ にそろえても同じである。

(P11) では左辺の個数測度を $m^s$ で割り、コンパクト化した $[0,\infty]$ 上で部分列極限を $\omega$ とする。§3 の下限で価格を任意の正の連続関数 $p$ に置き換えれば
$$
 D_*H_s(\alpha)\ge
 \int \psi(P_s,\mu_{x_s}^{(s)},p(x_1))d\theta_s-\int p\,d\omega .
$$
まとまりごとの位置は一様に $x_1+o(1)$、(P24) の移動も $o(1)$。閉単体の外の点を含めた全個数を課金し、補助格子の支出は $H_1\to\infty$ で消えるのでこの式となる。$p=\lambda$ で等号となり $\omega$ の全質量は $\alpha$。一定価格での積分内の微分可能性は §2 で得ているから、[PRICES §4](PRICES.md) と同じ任意の連続関数方向への微分で (P30) が出る。

(P10) では $N$ で個数を割った測度の極限を $\omega$ とし、[POLYNOMIAL §8](POLYNOMIAL.md) の各小区間で二乗和の下限に $p(x_1)(n_j+1)/N$ を足し、相加相乗平均を使う。補助点の総数は極限で無視できる。従って
$$
 D_*B_s\ge
 \int\sqrt{2p(x_1)P_s(\mathbf x)}J(x_s)d\theta_s-\int p\,d\omega .
$$
$p=Z_s^2/2$ で等号となり、同様に微分して (P31) が得られる。

**補助検査。** [layers.py](stability/layers.py) は、9 個の有理数の階段で全経路を直接列挙し、末尾の添字ごとに分けた (P20) の測度と 7,327 個の原子で照合する。区間の長さ、連続する添字での接続、偶奇による向きも点検する。さらに単位区間の端に原子と一次密度を置く例で、100 種類の有限格子最適化と (P27) の区間端の費用を有理数で検査した。これらは [補助ログ](results/layers.log) であり、連続分布全体への証明は本文の不等式による。
