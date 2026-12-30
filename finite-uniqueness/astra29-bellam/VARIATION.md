# 二階変分の恒等式

この節は有限個の正の幅があれば成り立つ。候補の順序や活性は仮定しない。木の記法と \(q_i,C,d,R,D,\lambda_i,h=\lambda_0(1)\) は [RATIO.md](RATIO.md) §1–2 に従う。\(K\) は微分中は固定する。計算に必要な関数は有理関数で、引数の近傍で滑らかである。

従来の [noon25-curvature](../noon25-curvature/PROOF.md) §3 から、節点の移動方向を引いてから微分する発想を借りた。ここでは関数の作用素をそのまま使う。行の未知の線形成分の多くを消すため、目的関数も \(1+Q\) で割る。

## 1　動く節点

\[
 \Phi=1-\frac{W_m(1)}{1+Q}=\frac{C+dH-KG}{1+Q},\qquad
 {\cal Z}_q(V)=\frac{V(1)}{1+q}-\frac{V(0)}q
 =\frac{R_V(0)/q-\int_0^1(1-t)D_V(t)\,dt}{1+q}.
\]
\(R_V=(q+t)V'-V,\ D_V=-V''\)。一段の作用を \(W^+=S(q,a,W)\)、その \(W\) に関する微分を \({\cal L}\) と書く。\(F(q,W)(t)=(1-t)W'(t)+tM(0)\)、\(B_q\) を \(F\) の同次部とし、\(F^{[1]}=\partial_q F+B_q F\) とする。微分の方向は
\[
 \rho=\dot r,\quad w_i=\dot a_i,\quad \eta_i=\dot q_i=\rho+\sum_{j\le i}w_j,\quad
 \epsilon=\eta_m,\qquad \ddot r=\ddot a_i=0.
\]
局所式で添字なしの \(q,\eta,W\) は一段の直前を指す。\(Z=q+a\)、\(B_+=B_Z\)、\(F_+=F(Z,W^+)\)。動く節点での一次・二次変分を
\[
 \theta=\dot W-\eta F,\qquad
 \zeta=\ddot W-2\eta B_q\theta-\eta^2 F^{[1]}
       =\dot\theta-\eta B_q\theta
\]
とする。

二つの列を
\[
 S_a-F_+=-aI,\qquad S_q+{\cal L}F-F_+=a^2 U                                      \tag{1}
\]
で定める。両辺とも \(K,W\) の同次一次式。関数 \(I,U\) の \(W\) に関する微分を \(I_h,U_h\) と書く。これは \(K=0\) に替えて \(W\) に変分を入れるだけである。(1) によれば
\[
 \theta^+={\cal L}\theta-a w I+a^2\eta U.                                           \tag{2}
\]
\(D_f=\partial_q+F\partial_W\) を入力を連続流に沿って動かす微分とする。出力を動かす項まで含めると、二列間には厳密な関係
\[
 (D_f-B_+)(-aI)=(\partial_a-B_+)(a^2U)
\]
がある。両辺に (1) を代入すると、混合偏微分は等しく、\(\partial_a F_+=F_q(Z,W^+)+B_+ S_a\)、\(D_f F_+=F_q(Z,W^+)+B_+(S_q+{\cal L}F)\) で他の項も一致する。

従って (2) を微分し \((\eta+w)B_+\theta^+\) を引くと
\[
\begin{aligned}
 \zeta^+={}&{\cal L}\zeta-Ew^2-2a G_1w\eta-a^2 H_1\eta^2
             -2aw I_h(\theta)+2a^2\eta U_h(\theta),\\
 E={}&I+a(\partial_a I-B_+I),\\
 G_1={}&-2U-a(\partial_a U-B_+U)=D_f I-B_+I,\\
 H_1={}&B_+U-D_f U.                                                               \tag{3}
\end{aligned}
\]
実際、\({\cal L}\theta\) から来る \(\theta\) の係数は \(w({\cal L}_a-B_+{\cal L})+\eta({\cal L}_q+{\cal L}B_q-B_+{\cal L})\)。これは (1) の \(W\) 微分を使うと残りの二列から来る係数と等しい。混合項にも同様に上の関係を使った。

## 2　端点込みの式

\[
\begin{gathered}
 \ell=\lambda_0(t)=1+Q-rh,\quad M_* =K-d/r,\quad \gamma=r/(1+r),\\
 l=\sum_i a_i w_i/(1-a_i),\quad V=\epsilon-\gamma\rho+l,\quad
 d'=CV-\epsilon,\quad
 d''=C(V^2-\rho^2/(1+r)^2+\sum_i w_i^2/(1-a_i)^2).
\end{gathered}
\]
初期条件は
\[
 \theta_0=-d'-\rho t M_*,\quad
 \zeta_0=-d''+(1-t)\rho^2 M_*+2t\rho d'/r-t\rho^2 d/r^2 .
\]
最後は \(F_m(1)=M_m(0)\)、\(F_m^{[1]}(1)=R_m(0)/Q^2\)、\(B_Q\theta_m(1)=\theta_m(0)/Q\) を使う。\(Z_m={\cal Z}_Q(W_m)\) とおく。望遠和にすると
\[
 (1+Q)\dot\Phi=(\ell M_*-Ch\gamma)\rho+(h(C-1)-K+Z_m)\epsilon
 +\sum_i\left[a_i\big(Ch/(1-a_i)+\lambda_i I_i\big)w_i
             -a_i^2\lambda_i U_i\,\eta_{i-1}\right],                                \tag{4}
\]
\[
\begin{aligned}
 (1+Q)\ddot\Phi={}&h d''+\ell(d\rho^2/r^2-2\rho d'/r)-(h-\ell)M_*\rho^2\\
 &+\epsilon^2\left[2(K-Z_m)/(1+Q)-R_m(0)/Q^2\right]+2\epsilon{\cal Z}_Q(\theta_m)\\
 &+\sum_i\lambda_i\left[Ew_i^2+2a_iG_1w_i\eta_{i-1}+a_i^2H_1\eta_{i-1}^2
             +2a_i w_i I_h(\theta_{i-1})-2a_i^2\eta_{i-1} U_h(\theta_{i-1})\right].   \tag{5}
\end{aligned}
\]
特に根の \(\Phi\) や一次微分をゼロとする必要はない。式 (5) は最小点を結ぶ線分上で使える。

### 実装での整理

\(x_i=w_i,\ y_i=a_i\eta_{i-1}/q_{i-1}\)、\(D_0=d_\rho\rho+d_\epsilon\epsilon\)、\(d_\rho=-C\gamma-rM_*,\ d_\epsilon=C-1\)。\(R_{\theta_0}(0)=D_0+Cl\)。\(P=P_m,\ b=P/[Q(1+Q)]\) とする。式 (5) の右辺は
\[
\begin{aligned}
 &J_{rr}\rho^2+2J_{re}\rho\epsilon+J_{ee}\epsilon^2+
 2(T_r\rho+T_e\epsilon)l+Ch\,l^2+
 2\epsilon[{\cal Z}_Q(\theta_m)-bD_0]\\
 &+\sum_i \left[e_i x_i^2+2g_i x_i y_i+h_i y_i^2+
  2a_i\lambda_i\big(x_i I_h(\theta_{i-1})-q y_i U_h(\theta_{i-1})\big)\right],           \tag{6}\\
 e_i&=Ch/(1-a_i)^2+\lambda_i E,\qquad g_i=q\lambda_i G_1,\qquad h_i=q^2\lambda_i H_1,\\
 T_r&=-Ch\gamma-\ell C/r,\quad T_e=Ch,\\
 J_{rr}&=Ch(\gamma^2-(1+r)^{-2})+\ell(d/r^2+2C/(1+r))-(h-\ell)M_*,\\
 J_{re}&=-Ch\gamma-\ell(C-1)/r+b d_\rho,\\
 J_{ee}&=Ch+2(K-Z_m)/(1+Q)-R_m(0)/Q^2+2b d_\epsilon .
\end{aligned}
\]
和の中の \(q\) は各段の直前である。記号 \(h_i\) は局所二次形式の成分で、全重量 \(h\) と区別する。

## 3　小幅で割らない評価

\(s=1-t,\ x=as,\ T=t+x\)。ここでは局所の引数 \(x\) を使う。割差に重複点があれば極限を取る。式 (1) に \(S=W(T)+atM(x)\) を入れると
\[
\begin{aligned}
 I&=s(M(x)-W'(T))-(1+a)tsM'(x)+t^2 M[x,a],\\
 J&=s(M(0)-W'(T))-tsM[0,x]+t^2 M'(x)+ats(M(0)-W'(x))/(q+x),\\
 U&=(J-I)/a.
\end{aligned}
\]
\(C^L_{uv}=-W[u,u,v]=\int_0^1(1-z)D(u+(v-u)z)\,dz\)、\(C^R_{uv}=-W[u,v,v]\) は重みを \(z\) にしたもの。\(D_{xT}=\int_0^1D(x+zt)\,dz\) とおく。割差の積の公式から
\[
 g_0=M[0,x]=\frac{R(0)/q-x C^L_{0x}}{q+x},\qquad
 g_1=M[x,a]=\frac{R(x)/(q+x)-at C^L_{xa}}{q+a}.
\]
\(I\) では \(M(x)-W'(T)=K-R(x)/(q+x)+tD_{xT}\)、\(M'(x)=R(x)/(q+x)^2\) を用いる。(1) の第二列を計算する途中式は次の通りである。\(J=(D_f S-S_a)/a\) とすれば
\[
 J=s(M(0)-W'(T))-ts g_0+t(t-x)M'(x)
        +tx(K-x g_0)/(q+x),\qquad a U=J-I .
\]
実際、\({\cal L}F\) の二枝を代入し \(M(0)-W'(x)=K-xg_0-(q+x)M'(x)\) を使う。
これから
\[
 J-I=-a s^2g_0+ts(M'(x)-g_0)+t^2(M'(x)-g_1)+ats(K-xg_0)/(q+x).
\]
\(M'(x)-g_0=-x(g_0+C^R_{0x})/(q+x)\)、\(M'(x)-g_1=at(g_1+C^L_{xa})/(q+x)\) とまとめると
\[
 U=\frac{t^3(g_1+C^L_{xa})-s^2 t(g_0+C^R_{0x})+st(K-xg_0)}{q+x}-s^2g_0.              \tag{7}
\]
従って小さい \(a\) で割る必要はない。\(R(x)=R(0)-\int_0^x(q+z)D(z)\,dz\)。以上の式は \(K,R(0),D\) だけで評価できる。

[ソース](cell.hpp) は値、\(\partial_t,\partial_t^2,\partial_a,D_f\) の五成分を積の法則で計算する。特別な微分は
\[
 D_fD(z)=(1-z)D'(z)-2D(z),\qquad
 D_f R(x)=qK-R(0)+q\int_0^x D(v)\,dv-(q+x)(1-x)D(x).
\]
\(\partial_t R(x)=a(q+x)D(x)\) などは通常の微分。積分平均の引数を \(b+zc\)、重みの0〜2次モーメントを \(m_0,m_1,m_2\) とする。引数の \(t\) 速度が \(v+zw\) のとき、一次微分は \(v m_0[D']+w m_1[D']\) に入る。二次微分は速度の二乗の積分が非負なので \((v^2m_0+2vwm_1+w^2m_2)[D'']\) に入る。流微分の \(1-b-zc\) と幅微分の引数速度は非負。これで符号が変わる重みを一つの平均で誤ってくくることを避ける。

## 4　測度による評価と方向の伝播

根 \(t=1\) は別計算。非根上で \(0\le t\le\tau\) として、式を
\[
 [c_0]+t[c_1]+t^2[c_2]+t^3[c_3]
\]
という**各点での包含**で計算する。各係数の実現値は \(t\) に依存してよい。積の4次以上は \(t^3\) でくくり、残りの \(t\) を \([0,\tau]\) で計算する。逆数だけは
\[
 \frac{1}{q+a(1-t)}=\frac{1+\delta t+\delta^2t^2}{q+a}+
 \frac{\delta^3t^3}{q+a(1-t)},\qquad\delta=a/(q+a)
\]
を直接使う。この等式は分母が正なら負の \(a\) にも使える。級数の打切り仮定はない。非根測度は正なので、左右の端点を積分した区間に真値が入る。必要なのは非根の0〜3次モーメントだけである。曲率に使う二次微分は全 \([0,1]\) で別に囲う。

各段の前の \(\theta\) も \(R_\theta(0),D_\theta(t)\) だけを追えばよい。同次伝播は [RATIO.md](RATIO.md) §2 の \(K=0\) の式で、源は (2) に従って
\[
 a(-r_I x_i+r_U y_i),\quad a(-d_I x_i+d_U y_i),\qquad
 (r_I,r_U)=(R_I(0),q R_U(0)),\quad(d_I,d_U)=(-I'',-q U'')
\]
をそれぞれ加える。ここで出力行の \(R_I(0)=Z I'(0)-I(0)\)。応答 \((\lambda_i I_h,q\lambda_i U_h)\) は \(R_\theta(0)=1,D_\theta=0\) のとき \((i_R,u_R)\)、\(R_\theta(0)=0,\ |D_\theta|\le1\) のとき区間 \(([i_D],[u_D])\) とする。一定の \(D_\theta=1\) も別に計算できる。

[identity.py](identity.py) は (1) の未整理の形と全接頭項の直接和を使い、(2)、(3) の混合項、(4)、(5) および隣接差方向を有理数で検算する。検算は恒等式の証明や区間被覆の代用にはしない。

## 追加の記号検算

[symbolic.py](symbolic.py) は異なる引数での \(W,W',W''\) を独立な文字とし、積と連鎖の法則で (1)–(3) と終端の行列を検算する。通常の再帰を2回微分して得た式と、移動する座標の応答を除いた変分式の両辺で、展開後の220個の単項式の係数がすべて一致した。割差を使う場合は分母を払う。重なる引数では連続延長を使う。[出力](logs/symbolic.txt) の raw terms は両辺の差で既に相殺した項を除いた個数である。区間の不等式はこの記号検算の対象に含まない。
