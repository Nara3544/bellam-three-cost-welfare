# 二階変分を隣接項・総量・二段の核に分ける恒等式

[二列の伝播 (W1) と復元 (W2)](../wide/FORMULAS.md) の主要部 \(\widehat T\) に対する変形である。以下の恒等式自体は \(r>0,\ 0<a_i<1\) の順序のない幅列で成立する。各行は有理関数で計算できる。[実装](normal.py) の添字は0始まりなので、式の \(i\) 段目が配列の \(i-1\) に当たる。

## 1　変数と一段での写像

\(q_i=r+\sum_{j\le i}a_j,\ Q=q_m,\ P_i=\prod_{j\le i}(1-a_j),\ C=(1+r)/P_m,\ d=C-1-Q\) とする。個別の段では \(q=q_{i-1}, a=a_i, b=1-a, Z=q_i=q+a, h_i=a/q\) と略す。変分は (W2) と同じ対数直線上、
\[
 \dot r=\rho,\quad \dot\ell_i=v_i,\quad \ell_i=-\log(1-a_i),\quad
 \eta_0=\rho+\xi,\quad w_i=bv_i,\quad \eta_i=\eta_{i-1}+w_i,\quad\epsilon=\eta_m.
\]
\(\xi\) は長さ0の先頭連続区間の速度で、元の問題では0。次の二つの成分と累積量を使う。
\[
 y_i=a\eta_{i-1}/q,\qquad x_i=w_i-y_i=Z(\eta_i/Z-\eta_{i-1}/q),
 \qquad z_i=(x_i,y_i)^{\mathsf T},\quad
 l_i=\sum_{j\le i}a_j v_j,\quad l_*=l_m .                                    \tag{S1}
\]
引数を (W1) の対数 \(s\) から \(t=1-e^{-s}\) に戻す。引数を表す \(y=1-t\) と成分 \(y_i\) は区別する。\(D=y\partial_t\)、プライムは通常の \(t\) 微分。段の直前の関数は
\[
 \begin{aligned}
 B_i(t)&=1+\sum_{j<i}g_j(1-yP_{i-1}/P_j),\qquad
 g_j(t)=\frac{a_j t}{q_j-a_jt},\\
 V_i(t)&=K(1+r-P_{i-1}y)+dB_i(t).
 \end{aligned}
\]
終端用に \(i=m+1\) も含める。実装では \(f(t)=v+e t+\sum c t^2/(1-kt)\) として保持する。\(B_i\) は \(\beta=P_{i-1}/P_j,\ f_j=q_j/(q_{j-1}+a_j\beta),\ k_j=a_j\beta/(q_{j-1}+a_j\beta)\) とすると
\[
 v=1+\sum(f_j-1),\quad e=\sum k_j f_j,\quad (c_j,k_j)=(k_j^2 f_j,k_j)
\]
である。

直前の任意の関数 \(f\) に対し次の行ベクトルを定める。右辺の \({\bf1}\) は \((1,1)\)。
\[
 \Delta_f=\frac{f(a)-f(0)}{a},\qquad
 {\cal F}_i(f)=\left(\frac{f(0)/q-\Delta_f}{Z},\frac{f'(0)-\Delta_f}{a}\right)
       +{\bf1}\sum_{j>i} h_j\frac{Df(1-P_{j-1}/P_{i-1})}{b}.              \tag{S2}
\]
これは (W1) の同次部の二列を \((w_i,\eta_{i-1})\) から \((x_i,y_i)\) に移し、最後に \(a\) で割ったもの。実際、観測項を \(P=f(0)/q-f(a)/Z,\ U=P+h_i(f'(0)-f(0)/q)\) とすると
\((P,P+qU/a)/a\) が括弧内である。未来に渡す関数はどちらも \(Df(1-by)/b\) となる。

新しい \(g_i\) から出る二列の同じ変換を \(X_i,Y_i\) と書く。添字を略し、\(\delta=a/Z\) とすると
\[
 X=\frac{t(2t-1-\delta t^2)-Zy}{Z^2(1-\delta t)^2},\qquad
 Y=-\frac{yt(2-\delta t)}{Z(1-\delta t)^2}.
\]
実際 (W1) の二列の \(g\) 関係の部分は \(d\) を除くと \(aX,\ a^2(Y-X)/q\) である。従って新たに発生する関数全体は \(a\Theta_i(t)z_i\) であり
\[
 \begin{aligned}
 \theta_i(t)&=y B_i'(1-by){\bf1}+(X_i(t),Y_i(t)),\\
 \Theta_i(t)&=K P_{i-1}y{\bf1}+d\theta_i(t).
 \end{aligned}                                                       \tag{S3}
\]
この \(\Theta_i\) は一段での発生係数だけを表す。(W1) の累積ベクトルとは異なる。

以下の行を定義する。
\[
 \begin{aligned}
 J_i&={\cal F}_i(1-P_{i-1}y),\qquad N_i=(1/(qZ),0)-J_i,\\
 B_i^*&={\cal F}_i(B_i)+\sum_{j>i}h_j(X_i,Y_i)(1-P_{j-1}/P_i),\\
 \Lambda_i&=K[J_i+(r/(qZ),0)]+d B_i^*,\qquad
 Y_i^*=\Theta_i(1-P_m/P_i)/Q .
 \end{aligned}
\]
すると (W2) の係数では \(P_i^*=a\Lambda_{ix},\ U_i^*=a^2(\Lambda_{iy}-\Lambda_{ix})/q\)。\(i<j\) に対し2行2列の核 \(U_{ij}\) を
\[
 (U_{ij})_{\alpha,\cdot}={\cal F}_j\!\left(s\mapsto
             \theta_{i,\alpha}(1-u+us)\right),\qquad u=P_{j-1}/P_i,\quad\alpha=x,y       \tag{S4}
\]
と定める。この式の \(s\) は \(t\) と同じ通常の引数である。先行段の \(\Theta_i\) のうち \(K\) の係数は伝播後 \(P_{j-1}(1-s)/b_i\) になる。ここに \({\cal F}_j\) を適用して \(a_i w_i\) を掛け、\(i<j\) を足すと \(l_{j-1}N_j\)。\(K\) を含む相互作用を核に残す必要がない。


## 2　単一段の二次形式

対称行列は左上、右上、右下の順に3成分で書く。各段で \(V=V_i\) とする。観測項からの行列 \(D_i^0\) は \(v+et\) の寄与と、各 \(ct^2/(1-kt)\) の寄与の和である。\(s=v-qe,\ w=(1-ka)^{-1},\ f=w(1+w)\) とすると順に
\[
 \begin{aligned}
 &\left((s+ad)/Z^2-ae/Z,\ -s/(qZ)-ae/Z,\ -e\right),\\
 &c\left(\frac aZ\left(\frac{aw}{Z}-(1+a)f\right),
             \frac{aw}{Z}-(1+a^2/Z)f,\ w-(1-q+a)f-qkw(w+2)\right).
 \end{aligned}                                                       \tag{S5}
\]
\(ad/Z^2\) は1回だけ加える。検算には \(t=0\) での関数発生 \(A_0=aV'(a)-ad/Z,\ B_0=da^2/(qZ)\) を使う。(W1) の三つの観測成分は
\[
 \begin{aligned}
 E_0&=V(a)/Z^2-V'(a)/Z-A_0/Z,\\
 F_0&=V(a)/Z^2-V'(a)/Z+(V'(0)-V(0)/q)/q-B_0/Z,\\
 L_0&=(1-2h_i)(V'(0)-V(0)/q)/q+h_i(D^2 V(0)+d/q)\\
    &\hspace{1cm}+V(a)/Z^2-(bV'(a)+dh_i)/Z-B_0/Z .
 \end{aligned}
\]
\(w_i=x_i+y_i,\ \eta_{i-1}=q y_i/a\) を代入すると行列は
\((E_0,E_0+qF_0/a,E_0+2qF_0/a+q^2 L_0/a^2)\) であり、整理すると (S5) になる。

一方、関数として後段に伝播する項には
\[
 \mathscr A=a(\partial_a-D),\quad
 E_g=X+\mathscr A X,\qquad G_g=2Y-X+\mathscr A Y,\qquad H_g=y-ZD Y
\]
を用いる。\(\partial_a\) は \(q,t\) 固定。実際 (W1) の第1列で \(V\) のシフトから出る項は
\((DV+a^2D^2 V)(1-by)/b^2\) で、他の二列にはない。\(d\) の係数は順に
\[
 (\partial_a-D)(aX),\quad
 (\partial_a-D)(a^2(Y-X)/q)=a((\partial_q-D)X+y/q),\quad
 (\partial_q-D)(a^2(Y-X)/q).
\]
中央の等式は (W1) の二通りの混合微分からも、\(X,Y\) を代入しても得られる。第1列に中央の \(q/a\) 倍を足すと \(G_g\)。さらに中央の \(q/a\) 倍と最後の \(q^2/a^2\) 倍を足し、\((q\partial_q+a\partial_a)Y=-Y\) を使うと \(H_g\) になる。

以上を組み合わせ、
\[
 \begin{gathered}
 H=\sum_i h_iB_i(0),\qquad H_e=V_{m+1}(0)/Q,\qquad
 D_i^{\rm end}=H_e+\sum_{j>i}U_j^*,\qquad
 \Delta_i=(2K+H-D_i^{\rm end}-P_i^*)/b,\\
 D_i=D_i^0+\Delta_i(1,1,1)+\sum_{j>i}h_j
 \left[\frac{(DV_i+a^2 D^2 V_i)(1-bc)}{b^2}(1,1,1)+
                d(E_g,G_g,H_g)(1-c)\right],\qquad c=P_{j-1}/P_i             \tag{S6}
 \end{gathered}
\]
とおく。\(\Delta_i\) は物理幅を動かした後で対数幅の直線に戻す補正である。

## 3　総量と両端

\[
 \begin{gathered}
   J=\sum_i h_i(1-P_{i-1}),\quad M=K-d/r,\quad
   u=B_{m+1}(0)/Q,\quad d_r=-Cr/(1+r),\quad d_e=C-1,\\
   T_r=(1+H)d_r-C(1+J)/r,\qquad T_e=C(1+H+u),\\
   R_i=(T_r/b){\bf1}+d_r B_i^*+M J_i,\qquad
   E_i^*=(T_e/b){\bf1}+d_e B_i^*+Y_i^*,\\
   A_{rr}=d(1+J)/r^2-M\sum_i h_i P_{i-1}
      +\frac{-K-d/r+MJ+H_e+\sum_i U_i^*-H}{1+r}
      +(1+H)d_r^2/C-2d_r(1+J)/r,\\
   A_{re}= M(1-P_m)/Q+d_r(1+H+u)-d_e(1+J)/r,\\
   A_{ee}= (V_{m+1}'(0)-H_e)/Q+C(1+H)+2d_e u .
 \end{gathered}
\]
ここで \(A\) は添字 \(r,e\) の対称行列。すると
\[
\begin{aligned}
 \widehat T''={}&(\rho,\epsilon)A(\rho,\epsilon)^{\mathsf T}
       +C(1+H)l_*^2+\sum_i z_i^{\mathsf T}D_i z_i\\
 &+2\sum_i a_i\big(\rho R_i+\epsilon E_i^*+C l_* B_i^*+K l_{i-1}N_i\big)z_i\\
 &+2d\sum_{i<j}a_i a_j z_i^{\mathsf T}U_{ij} z_j .                         \tag{S7}
\end{aligned}
\]
これが求める恒等式である。総量の整理は (W2) で
\[
 c=\epsilon+l_*-r\rho/(1+r),\quad Cc-\epsilon=d_r\rho+d_e\epsilon+C l_*,
 \qquad D=-(1+J)\rho/r+u\epsilon+\sum a_i B_i^*z_i
\]
とすればよい。初期変分の伝播による関数は \(M\rho(1-P_{i-1}y)\) なので、混合項に \(M J_i\) が現れる。終点への伝播では \(\theta_m(0)/Q\) が
\(M(1-P_m)\rho/Q+\sum_i a_i Y_i^*z_i\) となる。(W2) でこの \(\theta_m\) は累積変分を指す。残る \(2l_*(T_r\rho+T_e\epsilon)\) には \(l_*=\sum_i a_i(x_i+y_i)/b_i\) を代入した。

\(a_i=0\) も含める場合は (S5) など約分済みの式を使う。(S2) の差商を含む成分は
\[
 \left(\frac{v-qe}{qZ}-\sum\frac{ac}{Z(1-ka)},\ -\sum\frac{c}{1-ka}\right)
\]
と書ける。一般の解析関数でも \(a\downarrow0\) の極限は存在する。(S7) の等式は順序や領域の外でも成り立つので、適用領域の境界で近似列を内側に取る必要はない。

[有理数試験](test.py) は (W1) の列を使わず二重和の有理演算を2階まで微分する [direct](../wide/direct.py) と、(S7) の [quad](normal.py) を比較する。順序を逆にした列を含む \(m=1,\ldots,8\) の16例、432個の対角と極化の値で [完全一致](../logs/chain_test.txt) した。恒等式の論証と区別する。

