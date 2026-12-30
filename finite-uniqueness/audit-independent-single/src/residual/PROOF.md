# 定理27　残差の節点微分と、段数に依存しない上限

[先行研究の仮定 (H)](../../noon25-residual/PROOF.md) を証明する。離れた二つの内点の混合微分には、両方の点で「左右差と幅の二乗」の因子を付けられる。根の近くの粗い幅も、何段でも挿入できる幅0も許す。

同じ評価は木を任意の深さで切った残差に適用できる。さらに [定理28](DEPTH.md) で、二階微分の打切り誤差の最良の減衰率を求める。ここでの打切りは**子孫の深さ**で行う。[定理26](../contraction/PROOF.md) のように行のマクローリン展開を打ち切る操作とは異なる。

## 1　領域と木

[定理C](../../noon25-economics/PROOF.md) と同じ座標 \(\lambda_0=\log(1+r),\ \ell_i=-\log(1-a_i)\) を使う。\(\kappa_c=109/25,\ \kappa\in[403/100,\kappa_c]\)。\(L=\sum_i\ell_i\)、その他は [階段の定義](../BASE.md) に従う。
\[
 A=\sum_i a_i,\quad q_i=r+\sum_{j\le i}a_j,\quad Q=q_m,\quad
 C=(1+r)e^L,\quad d=C-1-Q .
\]
領域 \(E_m=E_m(\kappa_c)\) は次の通り。
\[
 \begin{gathered}
 0\le\ell_1\le\cdots\le\ell_m\le-\log(.69),\quad L\le1.1,\quad
 9/500\le r\le41/128,\\
 A\ge\max(.35,.315+r/2,.27+.73r),\qquad L-A\le.074,\qquad d\le\kappa_c r.
 \end{gathered}
\]
この節点の結果には第1行だけでよい。後の鋭い定数のために第2行も記した。

根 \(t=1\) から \(i=m,\ldots,1\) とたどる。段 \(i\) の直前の引数を \(t_i\) とする。次の二つの操作がある。
\[
 t_{i-1}=a_i+(1-a_i)t_i,\qquad
 \text{又は}\quad t_{i-1}=a_i(1-t_i).
\]
第2の操作をした順位だけを \(i_1>\cdots>i_j\) と記録し、これを深さ \(j\) の道と呼ぶ。零利得の道も残してよい。第2の操作のとき
\[
 \beta_i=q_i-a_i t_i,\qquad
 w_i=\frac{a_i t_i}{\beta_i}.
\]
第1の操作に重みは付けない。深さごとの量を
\[
 H_j=\sum_{\rm paths}\prod_{s=1}^j w_{i_s},\qquad
 G_j=\sum_{\rm paths}\beta_{i_j}\prod_{s=1}^j w_{i_s},\qquad
 F_j=\kappa G_j-dH_j\qquad(j\ge1)
\]
と定める。[根の再帰 (P1)](../contraction/PROOF.md) の展開から
\[
 T_\kappa=C-\sum_{j\ge1}F_j,\qquad
 T_\kappa^{(<n)}=C-\sum_{1\le j<n}F_j,\qquad
 D_n=T_\kappa^{(<n)}-T_\kappa=\sum_{j\ge n}F_j .                          \tag{N1}
\]
実際に右の操作で \(\kappa a_i t_i\) を加え、初期の \(-d\) も含むそれ以前の全ての項に \(w_i\) を掛ける。従って \(T_\kappa^{(<3)}=\widehat T_\kappa,\ D_3=\kappa R\)。[先行研究の定理B](../../noon25-economics/PROOF.md) と一致する。全段が有限なので、無限和の記号についても \(j>m\) の項は0。

## 2　節点対に関する主張

\(x_j=\ell_1+\cdots+\ell_j\) とし、差 \(x_j-x_{j-1}=\ell_j\) を通じて \(x_0\) も動かす。端点を含む節点の偏微分を \(D^{x}_j\)、\(\lambda_0\) の偏微分を \(\partial_0\) と書く。内点の重みを
\[
 b_j=\ell_{j+1}-\ell_j+\ell_{j+1}^2\quad(0<j<m),\qquad b_0=b_m=1
\]
とする。任意の \(|u_j|\le1\) と
\(F=u_0 C+\sum_{j=1}^m u_j F_j\) に対して、段数と係数によらない \(M\) があり
\[
 \begin{aligned}
 |D^x_jD^x_kF|&\le16M b_jb_k&& (k-j\ge2),\\
 |D^x_jD^x_{j+1}F|&\le4M,\\
 |\partial_0 D^x_jF|&\le4M b_j,\qquad |\partial_0^2 F|\le M .
 \end{aligned}                                                              \tag{N2}
\]
\(\ell_{j+1}<.4\) より \(b_j\le1.4\ell_{j+1}\)。従って内点の非隣接対に対しては特に \(23M b_j\ell_{k+1}\) が上限となる。これで (H) の全ての対を、絶対値で評価できた。

さらに対を足すと、任意の方向 \(v=(v_0,v_1,\ldots,v_m)\) について
\[
 \begin{gathered}
 V_j=\sum_{i=1}^jv_i,\quad V=V_m,\qquad
 \|v\|_*^2=v_0^2+V^2+\sum_{i=1}^m v_i^2,\\
 \boxed{\quad |F''[v,v]|\le 300M\|v\|_*^2 .\quad}                          \tag{N3}
\end{gathered}
\]
ここで \(v_0\) は \(\lambda_0\) の成分、\(V_0=0\) である。以下では \(M=10^{30}\) を使えることを示す。この粗い数値から \(\kappa R''\le\theta\widehat T_\kappa''\) の \(\theta<1\) は出ない。定理27はそこに至る途中の仮定 (H) と単独の一様有界性を解決する。

## 3　幅0の段を消す恒等式

\(\ell_i=0\) の段では第1の操作が恒等変換、第2の操作の重みは0になり、前後の \(q\) は同じである。よって各 \(F_j\) は0の段を消しても変わらない。これは幅の順序を外した場合も同じである。他の変数を固定し、隣接二変数を \(u,v\) とすると
\[
 f(u,0)=f(0,u).
\]
従って原点で \(f_1=f_2,\ f_{11}=f_{22}\) が成り立つ。\(D=\partial_u-\partial_v\) に対して
\[
 Df(u,v)=(u-v)(f_{11}-f_{12})(0,0)
             +\int_0^1(1-s)(u\partial_u+v\partial_v)^2 Df(su,sv)\,ds .
\]
\(0\le u\le v\) のとき、2階と3階の各成分の上限をそれぞれ \(M_2,M_3\) とすれば
\[
             |Df(u,v)|\le2(v-u)M_2+4v^2 M_3 .                         \tag{N4}
\]
この式の特徴は、必要な点では各幅が元の値以下になることである。

節点微分は内点で \(\partial_{\ell_j}-\partial_{\ell_{j+1}}\)、両端では \(-\partial_{\ell_1},\partial_{\ell_m}\)。離れた二つの内点は異なる四変数を使う。他の独立な変数の偏微分に対しても消去の恒等式が成り立つので、(N4) の右辺にもう一方の (N4) を適用できる。各幅を独立に小さくした箱で、\(\lambda_0,\ell_i\) の任意の6階以下の偏微分の絶対値が \(M\) 以下なら、二つの内点では \(4b_j\cdot4b_k M\) 以下。端点は単独の偏微分なので同じかそれ以下である。隣接対では普通に4成分を足せばよい。これで (N2) が従う。

## 4　全ての幅の箱での正則性

各幅を任意に減らした実の点を基準とする。幅の順序は不要である。任意の6個以下の座標をそれぞれ複素半径 \(1/4096\) で動かし、変化後をハットで表す。指数関数の導関数から
\[
 \epsilon=|\widehat r-r|+\sum_i|\widehat a_i-a_i|
          \le 6(1+41/128)e^{1/4096}/4096<.002 .
\]
実の引数は \([0,1]\) 内である。二分岐とも実の \(t\) に関する傾きの絶対値は1以下、幅の変化から加わる量は \(\Delta a(1-\widehat t)\) である。よって引数の差は帰納的に \(2\epsilon\) 以下で、\(|\widehat t|<1.01\)。従って
\[
 |\widehat\beta_i-\beta_i|
 \le|\widehat r-r|+\sum_{j<i}|\Delta a_j|
          +2|\Delta a_i|+2a_i\sum_{j>i}|\Delta a_j|\le2\epsilon.
\]
\(\beta_i\ge q_{i-1}\ge.018\) から
\[
 |\widehat \beta_i|\ge(2/3)q_{i-1},\qquad
 |\widehat w_i|\le2|\widehat a_i|/q_{i-1} .
\]
全ての道を一緒に足しても、重みの絶対値の積の和は
\[
 \prod_i(1+2|\widehat a_i|/q_{i-1})
 \le (Q/r)^2\exp(2\epsilon/r)<6000 .
\]
実際 \(1+2a_i/q_{i-1}\le(q_i/q_{i-1})^2,\ Q/r<63\) である。\(|\widehat C|<4.1,\ |\widehat d|<7,\ |\widehat\beta_i|<1.5\) なので、(N1) から上の全ての \(F\) で \(|\widehat F|<10^5\)。コーシーの微分評価をこの座標だけに適用し
\[
                 M=10^5\cdot6!\cdot4096^6<10^{30}
\]
で足りる。実の幅が0でも、正則近傍での微分として成立する。

## 5　節点の差を合計する

\(\sum D^x_j=0\) である。従って
\[
 F''[v,v]=v_0^2\partial_0^2 F+
 2v_0\sum_{j=1}^m V_j\partial_0 D^x_jF
      -\sum_{0\le j<k\le m}(V_j-V_k)^2D^x_jD^x_kF .
\]
以下、\(j\) に関して内点だけを足すと
\[
 \sum b_j\le (1+L)\ell_m<.84,\qquad
 \sum(m-j)b_j\le L+L^2\le2.31 .
\]
前者は \(\ell_{j+1}^2\le\ell_m\ell_{j+1}\)、後者の左右差部分は望遠和、二乗部分は \((m-j)\ell_{j+1}\le L\) を使う。そのため
\[
 \sum_{j=0}^m b_j<3,\qquad
 \sum_{j=0}^m b_j V_j^2\le
 V^2+2\sum_{0<j<m} b_j\left(V^2+(m-j)\sum_i v_i^2\right)\le5\|v\|_*^2 .
\]
隣接対は \(4M\sum_{i\ge1}v_i^2\) 以下。非隣接対の絶対値の和には全対を足した恒等式
\[
 \sum_{j<k} b_j b_k(V_j-V_k)^2=
     (\sum b_j)(\sum b_j V_j^2)-(\sum b_j V_j)^2
\]
を用いれば \(240M\|v\|_*^2\) 以下である。混合項は
\(8M|v_0|\sqrt{\sum b_j}\sqrt{\sum b_j V_j^2}\le32M\|v\|_*^2\)。
よって (N3) が示された。
