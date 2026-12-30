# 最も深い道の積から指数と先頭係数を求める

[定理37](LAST.md) の (Q20) を示す。\(m\) は正費用の個数、\(h=1/m\)、\(\varepsilon=\mathbf 1_{m\ {\rm even}}\)。以下の \(r,Q,C,K,d,f_*,s,M\) は [連続極限](../uniform-law/CURVE.md) の記号である。有限の階段では \(q_i=r_m+\sum_{j\le i}a_j,\ Q_m=q_m,\ C_m=(1+r_m)/\prod_{i=1}^m(1-a_i)\) とする。\(M_{m,0}=1/\pi_m(\{1\})\) は根の重みを1としたときの買い手の総重みである。

## 1　有限の積

最も深い道に沿って \(y_{m-1}=c_{m-1}\)、\(y_i=t_i(y_{i+1})\ (m-2\ge i\ge1)\) とおく。\(y_1=x_*\)。\(u_{m-1}=0\) を補助値として、\(m-2\ge i\ge1\) で
\[
 u_i=\frac{y_{i+1}-c_i}{1-c_i}=a_{i+1}(1-u_{i+1}).
\]
\(C_m E(c_i)=q_i,\ C_m f_i(1-c_i)=a_i\) であり、\(C_m E(y_i)=q_i-a_i u_i\) である。実際 \(E\) は \([c_{i-1},c_i]\) で傾き \(F_{i-1}\)、ここで \(c_0=r_m/(1+r_m)\) は仮想始点を表す。(Q2),(Q21) より正確に
\[
 \begin{split}
 w_*&=\frac1{M_{m,0}}\frac{a_m}{q_{m-1}}
                       \prod_{i=1}^{m-2}\frac{a_i u_i}{q_i-a_i u_i},\\
 g_-&=\frac1{1+r_m}\left(\prod_{i=1}^{m-2}a_i\right)
                      a_{m-1}^{\varepsilon}(1-a_{m-1})^{1-\varepsilon}.
 \end{split}                                                             \tag{Q25}
\]
有効な段数では \(a_i\asymp 1/m\)、\(r_m\to r>0,\ Q_m\to Q,\ M_{m,0}\to M(r)\) である。[定理20](../law/PROOF.md) とその証明を使った。特に
\[
 \prod_{i=1}^{m-2}\frac{u_i}{a_{i+1}}
 =\prod_{i=2}^{m-1}(1-u_i)\longrightarrow e^{r-Q}=f_*,
 \qquad \sum_{i=1}^{m-2}a_i u_i/q_i=O(h).
\]
第一式には \(u_i=a_{i+1}+O(h^2)\ (1\le i\le m-2)\) を使う。従って
\[
 P_m=\prod_{i=1}^m\frac{a_i^3}{q_i},\qquad
 w_*g_-\ \sim\ \frac{f_* Q}{(1+r)M(r)}
                     \frac{P_m}{a_1 a_{m-1}^{2-\varepsilon}a_m^2}.        \tag{Q26}
\]
最後の \(Q\) は分母に \(q_m\) が一つ足されたためである。

## 2　段数の密度を用いた和

[係数方程式](../differences/FORMAL.md) (F2),(F3) の \(b_0,b_1,v_0,v_1,r_1,Q_1\) を用いる。この節では \(\beta=b_0\) と書く。有限の辺の反転倍率 \(a_i/(1-a_i)\) とは別の量である。
\[
           v_0=1/\beta,\qquad
           b_1=-\beta^2 v_1+\tfrac12\beta\beta'.
\]
第二式は \(h=\int_q^{q+hb}v\) の二次項を0とする式である。これらの関数は固定区間上で滑らかで、\(\beta>0\)。[試験幅の構成](../differences/ERROR.md) §2 と [真の解との比較](../INTERLACE.md) §4 により、試験節点 \(\hat q_i\) とその両端 \(\hat r,\hat Q\) について一様に
\[
 \begin{gathered}
 \hat r=r+hr_1+O(h^2),\qquad \hat Q=Q+hQ_1+O(h^2),\\
 \int_{\hat q_{i-1}}^{\hat q_i} v(\cdot,h)=hZ,\qquad
 Z=1+O(h^{12}),\quad v(\cdot,h)=v_0+hv_1+O(h^2),\\
 |q_i-\hat q_i|=O(h^{11/2}),\qquad
 a_i=h\beta(\hat q_{i-1})+h^2 b_1(\hat q_{i-1})+O(h^3).
 \end{gathered}
\]
最後の行には、最適な幅と試験幅のベクトルのユークリッド距離が \(O(h^6)\) で、累積時には \(\sqrt{m+1}\) 倍で済むことを使った。ここでは先頭二項だけが必要である。

\[
 F=3\log\beta-\log q,\qquad U=3b_1/\beta-\beta/q
\]
とおく。従って
\[
 \log P_m=-3m\log m+\sum_{i=1}^m F(\hat q_{i-1})
                     +h\sum_{i=1}^m U(\hat q_{i-1})+O(h).
\]
分母は節点の右端であることが \(U\) の第二項に現れる。等間隔の変数 \(z=\int_{\hat r}^q v(\cdot,h)/Z\) を用いると、逆関数の二階までの微分は一様有界である。台形則によって
\[
 \sum_{i=1}^m F(\hat q_{i-1})=
 h^{-1}\int_{\hat r}^{\hat Q} F(v_0+hv_1)\,dq
           +\tfrac12\{F(r)-F(Q)\}+O(h).
\]
ここで \(F(v_0+hv_1)\) は積である。\(U\) の和に \(h\) を掛けたものは \(\int_r^Q U v_0\,dq+O(h)\) である。これに \(b_1\) の等式を使い、対数の境界項をまとめると
\[
 \begin{split}
 \log P_m&=-3m\log m+m\lambda_0+\lambda_1+O(1/m),\\
 \lambda_0&=\int_r^Q F/\beta\,dq,\\
 \lambda_1&=\frac{Q_1 F(Q)}{\beta(Q)}-\frac{r_1 F(r)}{\beta(r)}
       +\int_r^Q (F-3)v_1\,dq-\tfrac12\log(Q/r).
 \end{split}                                                            \tag{Q27}
\]
実際 \(U v_0=-3v_1+3\beta'/(2\beta)-1/q\) なので \(\log\beta\) の項はちょうど消える。ここでの \(\lambda_0,\lambda_1\) は積の対数に対する係数で、留保確率とは無関係である。

## 3　答え

\(a_1\sim h\beta(r)\)、\(a_{m-1},a_m\sim h\beta(Q)\) なので (Q26),(Q27) を合わせると [式 (Q20)](LAST.md) が得られる。係数は
\[
 \boxed{\qquad
       \rho=e^{\lambda_0},\qquad
       C_\varepsilon=\frac{\chi\,e^{\lambda_1}f_* Q}
          {M(r)(1+r)\,\beta(r)\,\beta(Q)^{\,4-\varepsilon}}.
 \qquad}
\]
とくに \(C_1/C_0=\beta(Q)\)。積と和の導出に有限の値からの回帰は使っていない。数値を得る際の実装と独立な有限の照合は [検算の解説](VERIFY.md) に記す。
