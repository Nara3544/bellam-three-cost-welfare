# 主要部の完全な二階微分と左端の自由な変分

[木と幅の定義](../residual/PROOF.md) を使う。ここでは \(\widehat T\) の木を2世代まで残す。以下の恒等式は幅の順序を使わず、幅0のまま全ての方向を動かせる。連続部分が長さ0のときも、その長さの微分を新たな自由度として含む。この扱いが必要な理由は [連続部分の分離](LIMIT.md) にある。

## 1　関数と観測値を並べる

\(K=\kappa,\ P_i=\prod_{j\le i}(1-a_j),\ s_i=-\log P_i,\ h_i=a_i/q_{i-1}\)。
局所的に \(q=q_{i-1},\ a=a_i,\ b=1-a,\ Z=q+a,\ \ell=-\log b\) と略す。この補論だけは \(t\) を**対数**引数とし、\(y=e^{-t}\) とする。
\[
 g(q,a;t)=\frac{Z}{q+ay}-1,\quad
 V_0(t)=K(1+r-y)+d,\quad H_0=0,
\quad
 V^+(t)=V(t+\ell)+dg(q,a;t),\qquad H^+=H+h_iV(0).
\]
すると
\[
 \widehat T=C-2K(Q-r)+H_m .
\]
実際、\(V_i(t)=K(1+r-P_i y)+d[1+\sum_{j\le i}g(q_{j-1},a_j;t+s_i-s_j)]\)。
\(H_m\) に代入すると [先行の定理B](../../noon25-economics/PROOF.md) の二重和になる。同じ式は [深さごとの展開](../residual/PROOF.md) で深さ1と2を足しても得られる。先頭に微小な連続長 \(X\) を挿入するときは \(q_0=r+X,\ C=(1+r)e^X/P_m,\ Q=q_m\) とし、初期値は
\[
 \begin{aligned}
 V_0(t)&=K(1+r-e^{-X}y)+d\left(1+\int_r^{q_0}
                    \frac{1-e^{u-q_0}y}{u}\,du\right),\\
 H_0&=K X+d\log(q_0/r)+O(X^3).
 \end{aligned}
\]
最後の誤差は2階まで消える。\(X\) を細分すると \(dV/dX=V_t+d(1-y)/q,\ dH/dX=V(0)/q\) となり、上の積分と展開が従う。以下は \(X=0\) で評価する。

## 2　動く節点での二列

変分を
\[
 \dot r=\rho,\quad\dot X=\xi,\quad\dot\ell_i=v_i,\quad w_i=(1-a_i)v_i,
 \qquad\eta_i=\rho+\xi+\sum_{j\le i}w_j,\qquad \epsilon=\eta_m
\]
と書く。まず \(r,a_i,X\) を直線上で動かし、\(d\) を独立に固定する。\(\mathscr V=(V,H)\) として
\[
 F=(V_t+d(1-y)/q,V(0)/q),\qquad
 B_q(Y,j)=(Y_t,Y(0)/q),\qquad D_f=\partial_q+F\partial_{\mathscr V}.
\]
\(\Theta=\dot{\mathscr V}-\eta F,\ \Xi=\dot\Theta-\eta B_q\Theta\) を用いる。
一段の写像 \(S\) の同次部は
\(\mathcal L(Y,j)=(Y(t+\ell),j+h_iY(0))\)。
\[
 \begin{array}{ll}
 {\bf P}=\partial_a S-F_+=(A,P),&
 {\bf U}=D_f S-F_+=(B,U),\\[2pt]
 A=\frac a b V_t(t+\ell)+d[g_a-g_t-(1-y)/Z],&
 B=d[(1-by)/q+g_q-g_t-(1-y)/Z],\\
 P=V(0)/q-V(\ell)/Z,&
 U=P+h_i[V_t(0)-V(0)/q].
 \end{array}
\]
ここで \(\eta=\eta_{i-1}\)。従って
\[
 \begin{aligned}
 \Theta_i&=\mathcal L\Theta_{i-1}+{\bf P}w_i+{\bf U}\eta,\\
 \Xi_i&=\mathcal L\Xi_{i-1}
     +{\bf E}w_i^2+2{\bf F}w_i\eta+{\bf L}\eta^2
     +2[{\bf P}_{h}(\Theta_{i-1})w_i+{\bf U}_{h}(\Theta_{i-1})\eta],\\
 {\bf E}&=(\partial_a-B_Z){\bf P},\qquad
 {\bf F}=(\partial_a-B_Z){\bf U}=(D_f-B_Z){\bf P},\qquad
 {\bf L}=(D_f-B_Z){\bf U}.
 \end{aligned}                                                        \tag{W1}
\]
下添字 \(h\) は \(d=0\) とし入力を変分に替える同次部。[動く節点の公式](../VARIATION.md) §1 と同じく、一行目を微分して \((\eta+w_i)B_Z\Theta_i\) を引けば二行目になる。混合微分の対称性は \(F_+\) の引数 \(Z\) の変化率が両微分で1、入力の変化率がそれぞれ \(\partial_a S,D_fS\) であることから従う。

\(\mathcal M=K-d/r\) とおくと、初期値は
\[
 \Theta_0=(\mathcal M(1-y),-K-d/r)\rho,\qquad
 \Xi_0=(d(1-y)/r^2-\mathcal M y,d/r^2)\rho^2 .
\]
実際 \(\xi=0\) のときは初期値の微分から従う。連続長の微分は \(F\) そのもので、そのときの \(\Theta\) の長さによる微分も \(B_q\Theta\) となるので、一般の \(\xi\) でも同じである。

## 3　端点と速度の復元

\(\Theta_i\) の第1成分を \(\theta_i\) とする。一段直後の関数の対を終点のスカラーに送る写像は
\[
 {\cal P}_i(Y,j)=j+\sum_{u>i} h_uY(s_{u-1}-s_i).
\]
列 \(P_i^*,U_i^*,E_i,F_i,L_i\) は (W1) の太字の列をこの写像に入れたもの。\(D_P,D_U\) は最初の二列の \(d\) による微分で、\(V\) の \(d\) 依存も含める。
\[
 \begin{gathered}
 J=\sum h_i(1-P_{i-1}),\quad H_D=\partial_d H_m,\quad
 H_r=-K-d/r+\mathcal M J,\quad H_e=V_m(0)/Q,\\
 H_{rr}=d(1+J)/r^2-\mathcal M\sum h_iP_{i-1},\qquad
 H_{ee}=(\partial_t V_m(0)-H_e)/Q,\\
 c=\rho/(1+r)+\xi+\sum v_i,\qquad
 D=-(1+J)\rho/r+\epsilon\partial_d H_e
       +\sum [D_{P,i}w_i+D_{U,i}\eta_{i-1}].
 \end{gathered}
\]
以上の記号で、\((\log(1+r),X,\ell)\) の直線上の二階微分は
\[
 \begin{aligned}
 \widehat T''={}&
 \left[H_{rr}+\frac{H_r+H_e-H_D+\sum U_i^*}{1+r}\right]\rho^2
 +H_{ee}\epsilon^2+2\epsilon\,\theta_m(0)/Q\\
 &+ C(1+H_D)c^2+2(Cc-\epsilon)D\\
 &+\sum_i[(E_i+\Delta_i)w_i^2+2F_iw_i\eta_{i-1}+L_i\eta_{i-1}^2]\\
 &+2\sum_i {\cal P}_i[{\bf P}_h(\Theta_{i-1})w_i+
                       {\bf U}_h(\Theta_{i-1})\eta_{i-1}],\\
 \Delta_i={}&\frac{2K+H_D-H_e-P_i^*-\sum_{j>i}U_j^*}{1-a_i}.
 \end{aligned}                                                          \tag{W2}
\]
実際、固定 \(d\) での \(H_m'\) は
\(H_r\rho+H_e\epsilon+\sum_i(P_i^*w_i+U_i^*\eta_{i-1})\)。
これを \(d\) で微分すると \(D\)。固定 \(d\) での二階微分には \(\Xi_m\) の第2成分以外に、終端から \(2\epsilon\theta_m(0)/Q+H_{ee}\epsilon^2\) が加わる。最後に
\[
 \ddot r=\rho^2/(1+r),\quad \ddot a_i=-w_i^2/(1-a_i),\quad
 \ddot C=Cc^2,\quad \dot d=Cc-\epsilon,\quad\ddot d=\ddot C-\ddot Q
\]
を入れる。\(d\) には一次なので \((\dot d)^2\) の項はない。これが (W2) の全項である。

[有理数での検査](direct.py) の direct は §1 の二重和そのもの、chart は (W2) を計算する。\(X\) の2次係数には
\(\int_r^{r+X}(1-y e^{u-r-X})du/u=(1-y)X/r+[y/r-(1-y)/r^2]X^2/2+O(X^3)\)
を使った。1〜8段、二つのオッズ、対角と全ての二成分の和に対し [432件](../logs/wide_direct.txt) で一致した。これは恒等式の検算であり、(W2) 全体の正定値を有限個の試験で推論しない。
