# 補論　端点の変分と2回目の枝

[定理48](PROOF.md) の \(B=0\) において \(r\) と \(B\) だけを動かす。\(B=0\) の微分はその点での連続流の式 (M2) による。途中の幅を固定するので変分前の \(A=\sum a_i\) と \(L=\sum\ell_i\) をこの補論では固定した記号として使う。\(v_i=\sum_{j\le i}a_j,\ P_i=\prod_{j\le i}(1-a_j)\)。
\[
 S=r+B,\quad Q=S+A,\quad g=e^L,\quad\alpha=g-1,\quad\delta=\alpha-A,
 \quad C=(1+r)e^B g,\quad d=C-1-Q .
\]
\(B=0\) で \(d=\delta+r\alpha,\ k=K-d/r\)。この補論の \(k\) は局所係数であり、支持点数に使う記号とは別である。

## 1　二つの速度の行列

[木の展開](../residual/PROOF.md) で \(z\) を枝選択回数の変数とし、\(M=1+H\) とする。最初は真の木を考え、後で深さ2の打切りを入れる。\(M,G\) は \(r\) から \(S\) まで連続に進んだ後、残りの幅を処理した値である。\(1+Q+dM-KG\) が目的関数である。

\(S\) 固定での偏微分を添字 \(r\) で表す。連続位置 \(r\) から最後で評価する作用のモーメントを \(\mathcal M,\mathcal J\) とする。引数が順に定数1と \(t\) のときの値で、\(\mathcal M=M\)。[モーメントの方程式](../wide/MOMENTS.md) から
\[
 M_r=-z\mathcal J/r,\quad G_r=-z\mathcal J=rM_r,\quad
 M_{rr}=z\mathcal J/r^2+z(\mathcal M-\mathcal J)/r .
\]
\(G_r\) は始端で生じる \(z t\) の項を失うことによる。真の木では \(z=1\)、打切りでは各辺の \(z^2\) までの係数を足す。この規則で \(z\mathcal J,z(\mathcal M-\mathcal J)\) を評価した結果を \(J,Z\) とする。特に打切りの場合には右側の木で許す追加の枝は1回だけである。

以下 \(B=0\)。プライムは \(B\) と幅を固定して \(r\) を動かす微分。したがって \(S\) も同速で動く。
\[
 h=H,\quad w=-H',\quad u=H''/2,\qquad V_2=-G',\quad V_3=G''/2,\qquad
 p=(g+\alpha h-dw+K V_2)/(1+r).
\]
速度の座標を \(b=-\dot B,\ e=\dot S\) とする。\(\dot r=b+e\) であり、\(\ddot r=\ddot S=(b+e)^2/(1+r)\)。二階微分は
\[
 \begin{pmatrix}
 (r-1)g(1+h)+(2g+d/r^2)J-kZ & -g(1+h-rw)+kJ'+\delta J/r^2\\
 * & 2du-2\alpha w-2K V_3
 \end{pmatrix}
 +p\,{\bf 1}{\bf 1}^{\mathsf T},\qquad {\bf1}=(1,1)^{\mathsf T} .          \tag{E51}
\]
これから行列そのものと \((b,e)\) の二次形式を同一視する。実際、この座標の方向は「\(S\) 固定で \(r\) を動かす」と「\(B\) 固定で \(r\) を動かす」である。前者に対して
\(F_r=-rg M+(d-Kr)M_r=-rg M+kJ\) が \(B=0\) で成り立つ。さらに \(S\) 固定なら \(d_{rr}=(r-1)g\) なので左上成分になり、\(B\) 固定では \(k'=\delta/r^2\) より混合成分になる。右下は \(d'=\alpha\) から従い、加速度の寄与が \(p\) となる。

## 2　真の木と簡約した行列

\(E_{ij}\) は通常の行列単位、\(I_*={\bf1}{\bf1}^{\mathsf T}\) と書く。今後は二階微分を **\(r^2\) 倍** する。次の行列を使う。
\[
 \begin{aligned}
 a&=r^2\left[\begin{pmatrix}-1-Q-(1+r)K&-1-K\\-1-K&0\end{pmatrix}
                  +\frac{\alpha}{1+r}I_*\right],\\
 c&=2d E_{22},\qquad
 b_* = r\left[\begin{pmatrix}0&r(1+K)-\delta\\r(1+K)-\delta&-2\alpha\end{pmatrix}
                  -\frac d{1+r}I_*\right],\\
 B_*&=\begin{pmatrix}
 (r-1)g r^2+(2g r^2+d)(1+A)+k r^2 A&\delta(1+A)-r^2g\\ *&0
 \end{pmatrix}+\frac{g r^2}{1+r}I_* .
 \end{aligned}                                                          \tag{E52}
\]
真の木では \(J=1+A-rh,\ Z=(1+r)h-A,\ J'=-h+rw\)。これは各段で \(q+t\) が \(q+a_i+t\) に移ることによる。[式 (S5)](../stieltjes/RESIDUE.md) の \(\mu,R\) を使う。式 (E51) に代入すると、\(V_2,V_3\) の項を除いた真の行列は
\[
 U=B_*+h a+rw b_*+r^2 u c
   =B_*+\int\left(\frac a{r+t}+\frac{r b_*}{(r+t)^2}+\frac{r^2 c}{(r+t)^3}\right)d\mu(t).
                                                                         \tag{E53}
\]
また \(V_2=\int R(t)(r+t)^{-2}d\mu(t),\ V_3=\int R(t)(r+t)^{-3}d\mu(t)\)。

打切りでも \(V_2,V_3\) を除いた同様の行列を \(\widehat U\)、差を \(D_2=U-\widehat U\) とする。\(V_2,V_3\) はそれぞれ打切りのとき非負、真のときはその打切りの値以上である。道ごとに最後の分母が消え、残りの逆数の積が完全単調だからである。従って次の表の二つの場合に
\[
 \begin{array}{c|cc}
 F & \eta& \sigma\\ \hline
 \widehat T&1&1\\
 T-\tfrac14\widehat T&-1/3&4/3
 \end{array}
 \qquad
 r^2\sigma F''\succeq U-2K\sigma r^2 V_3 E_{22}-\eta D_2 .                 \tag{E54}
\]
ここで \(\succeq\) は差が半正定値という意味である。

## 3　差を2回目の枝の場所でまとめる

根から最初に段 \(i\)、2回目に段 \(j<i\) の枝を選んだとする。添字の付け方は [式 (N1)](../residual/PROOF.md) と同じである。
\[
 \begin{gathered}
 v=v_{i-1},\quad t=1-P_{i-1}/P_j,\quad z_0=a_j(1-t),\quad
 y=v_{j-1}+z_0\le v,\quad q=r+y,\quad
 s=r/q,\quad p=r/(r+v),\quad l=p+s,\\
 f_{ij}=\frac{a_i a_j t}{r+v},\qquad
 h_*=m_{j-1}(z_0;r)-1,\qquad w_*=-h_*',\qquad u_*=h_*''/2 .
 \end{gathered}
\]
\(m_i\) は [式 (S1)](../stieltjes/RESIDUE.md) の同次行である。ここでの \(p\) は式 (E51) の加速度係数とは別に規格化した分母の逆数。根から2回までの重みは \(f_{ij}/q\)、その先で1回以上選択する重みの合計は \(f_{ij}h_*/q\) である。
\[
 \begin{split}
 B_0&=\begin{pmatrix}
 (2g r^2+d)(1-s)-kr\,[s-r(1-s)]&(1-s)(\delta-kr l)\\
 *&0
 \end{pmatrix},\\
 B_{ij}&=B_0+
 \frac{h_*}{q}\left(a+l b_*+(p^2+ps+s^2)c\right)
 +\frac{r w_*}{q}(b_*+l c)+\frac{r^2 u_*}{q}c,\\
                   D_2&=\sum_{i>j} f_{ij} B_{ij}.                         \tag{E55}
 \end{split}
\]
この等式の要点は、1回選んだ後にも残っている \(J,Z\) の寄与である。実際、\(J-\widehat J\) は2回以上選んだ全ての道の終端引数を重み付きで足したもの、\(Z-\widehat Z\) は同様に1からその引数を引いたものの和。選択後の行では \(r m_{j-1}+\mathcal J_{\rm row}=r+y\) なので、一組 \((i,j)\) からの寄与はそれぞれ
\[
 \frac{f_{ij}}q (y-rh_*),\qquad
 \frac{f_{ij}}q (1-y+(1+r)h_*).
\]
一方、\(H-\widehat H\) への寄与は前述の \(D=f_{ij}h_*/q\)。従って \(J-\widehat J\) への寄与を \(f_{ij}y/q-rD\)、\(Z-\widehat Z\) への寄与を \(f_{ij}(1-y)/q+(1+r)D\) と分けると、(E51) のうち \(D,-D',D''/2\) から出る行列は (E53) と同じ係数 \(a,r b_*,r^2 c\) になる。残りは \(f_{ij}B_0\) である。最後に \((f_{ij}/q)'=-(l/r) f_{ij}/q\)、二階微分の半分は \((p^2+ps+s^2) f_{ij}/(r^2 q)\) を使って (E55) を得る。

[有理数の検算](paths.py) は、\(B\) の微小な連続長を直接進めて計算した真の木の二階微分、[打切りの直接の二重和](../wide/direct.py) の二階微分と (E51) を比較する。(E55) も別に行を作って検算した。三つ目以後の利得の \(V_2,V_3\) を (E55) に戻してから (E51) との差に一致させている。

