# 端点を含む二階変分と二成分の伝播

[二階変分の恒等式](../VARIATION.md) §§1–2 の記号を使う。ここでは \(T_K=1+Q-W_m(1)\) に固定し、\(K\) は線分上で変えない。\(h=\lambda_0(1),\ N=\lambda_0(t)=1+Q-rh,\ M_*=K-d/r,\ \gamma=r/(1+r)\) とする。これまで \(w_i=ma_i\) と書いたので、幅の微分を \(v_i=\dot a_i\) と書く。

## 1　局所座標

\[
 \rho=\dot r,\quad \eta_i=\dot q_i,\quad \epsilon=\dot Q,\quad
 \phi_i=\eta_i/q_i,\quad y_i=a_i\phi_{i-1},\quad
 x_i=v_i-y_i=q_i(\phi_i-\phi_{i-1}),\quad z_i=(x_i,y_i)^\top .
\]
各段の左端を \(q\)、右端を \(Z=q+a\) と書く。\(I,U,E,G_1,H_1\) は [二階変分](../VARIATION.md) (1)–(3) と同じ関数であり、この文書の \(J=I-qU\) はその文書の §3 の途中式とは異なる。
\[
 L=(I,J),\quad {\cal E}=E,\quad {\cal G}=E+qG_1,\quad
 {\cal H}=E+2qG_1+q^2 H_1.
\]
\(L_h\) は \(K\) を0として行変分を入れる同次部。
\(\mu_i=\mathcal L_i\cdots\mathcal L_1(-1)\) とし、
\(\tilde\lambda_i\) は終端 \(t=0\) の測度を \(1/Q\) 倍したもの、\(b=\tilde\lambda_0(1)\) とする。
\[
 \begin{aligned}
 l&=\sum a_i v_i/(1-a_i),\quad D_0=d_r\rho+d_e\epsilon,\quad
 d_r=-C\gamma-r M_*,\quad d_e=C-1,\\
 \theta_i&=-\rho M_*(q_i+t)+(D_0+Cl)\mu_i+\hat\theta_i,\\
 \hat\theta_0&=0,\qquad
 \hat\theta_i={\cal L}_i\hat\theta_{i-1}-a_i L_i z_i .
 \end{aligned}
\]
この式は \({\cal L}(q+t)=Z+t\) と \(\theta_0=-\dot d-\rho t M_*\) から出る。\(L_h(q+t)=0\) でもある。行ベクトルを
\[
 B_i=\lambda_i L_h(\mu_{i-1}),\quad Y_i=\tilde\lambda_i L_i,\quad
 V_i(\Theta)=\lambda_i L_h(\Theta)
\]
と書く。

## 2　恒等式

\[
\begin{aligned}
 T_K''={}&J_{rr}\rho^2+2J_{re}\rho\epsilon+J_{ee}\epsilon^2
       +2(T_r\rho+T_e\epsilon)l+Ch\,l^2+\sum_i z_i^\top M_i^0 z_i\\
 &+2\sum_i a_i\big[(D_0+Cl)B_i+\epsilon Y_i+V_i(\hat\theta_{i-1})\big]z_i ,
                                                                            \tag{H1}\\
 M_i^0={}&\frac{Ch}{(1-a)^2}\begin{pmatrix}1&1\\1&1\end{pmatrix}
       +\lambda_i\begin{pmatrix}{\cal E}&{\cal G}\\{\cal G}&{\cal H}\end{pmatrix},\\
 T_r={}&-Ch\gamma-N C/r,\qquad T_e=Ch+C b,\\
 J_{rr}={}&Ch(\gamma^2-(1+r)^{-2})+N(d/r^2+2C/(1+r))-(h-N)M_*,\\
 J_{re}={}&-Ch\gamma-N(C-1)/r+M_*+b d_r,\qquad
 J_{ee}=Ch-R_m(0)/Q^2+2b d_e .
\end{aligned}
\]
実際、[二階変分](../VARIATION.md) (5) の右辺で第2行を
\(-\epsilon^2 R_m(0)/Q^2-2\epsilon\theta_m(0)/Q\)
に置き換えれば \(T_K''\) になる。後者は
\(2\epsilon[\rho M_*+b(D_0+Cl)+\sum_i a_iY_i z_i]\)。
\(v_i=x_i+y_i,\ a_i\eta_{i-1}=q y_i\) を代入し項別に集めると (H1) を得る。これは端点の停留や \(T_K=0\) を用いない恒等式である。最初の全成分1の行列は半正定値なので、その係数を同じ下限に置き換えてよい。

## 3　局所項の計算

[実装](energy.hpp) の build に対応する。ここだけ引数を \(t,\ s=1-t,\ x=as,\ w=q+x,\ T=t+x,\ \delta=a/Z,\ h_t=1-\delta t\) とする。[二階変分](../VARIATION.md) §3 の割差と同じ \(D_{xT},L_0=C^L_{xa},B_0=C^R_{0x}\) を使う。\(R_x=R(x)\) と書くと
\[
\begin{aligned}
 I={}&Ks+R_x\left(\frac{t^2}{wZ}-\frac{Zs+ts}{w^2}\right)
         +st D_{xT}-\delta t^3 L_0,\\
 J={}&K s^2/h_t-R_x Zst/w^2+
          stD_{xT}-t^3 L_0+
          (s^2(t+x)+stx^2/w)B_0.                                          \tag{H2}
\end{aligned}
\]
実際、[同じ式](../VARIATION.md) (7) に
\(g_0=R_x/(qw)+x B_0/q,\ g_1=R_x/(wZ)-\delta tL_0\)
を入れる。第1式は \(R(0)-R_x=\int_0^x(q+z)D(z)\,dz\) からも分かる。

\[
 {\cal A}=a(\partial_a-s\partial_t),\qquad
 {\cal C}={\cal A}+q(D_f-s\partial_t).
\]
出力の \(B_+\) は \(s\partial_t+t\,\mathrm{ev}_0/Z\)。従って
\[
 {\cal E}=I+{\cal A}I-\delta t I(0),\quad
 {\cal G}=2J-I+{\cal A}J-\delta t J(0),\quad
 {\cal H}=J+{\cal C}J-t J(0).                                                \tag{H3}
\]
最後は \(q(D_f-B_+)I=qG_1\) を使う。

### アフィン成分

\(D=0\) のとき (H2) で \(R_x=R(0)\) は定数。[reduce.py](reduce.py) は
\(z=Z,\ d=\delta,\ R=R(0)/Z^2,\ l=1/h_t\) を文字として分母を払う。
\(Z\partial_a\) と \(Z D_f\) の \(R\) への作用は順に \(-2R,\ (1-d)K-zR-2R\)。この二つの導分と \(\partial_t\) により (H3) の各式を作り、\(I,J,{\cal E},{\cal G},{\cal H}\) の各関数を \(K,R\) について分ける。根 \(t=1\) での値は順に
\[
 R/(1-d),\quad0,\quad(1+a)R-dK,\quad -R/(1-d)-dK,\quad -K.
\]
非根では各係数を厳密に
\[
 c_0+(Z+t)c_1+t c_2+t^2 c_3+t^3 c_4(t)/h_t^3
\]
に分解する。\(Z+t\) の積分は通常終端の非根では \(Q-Z\)、ゼロ終端の \(1/Q\) 倍では1である。これを使い、残りは正の0～3次モーメントで囲う。\(c_4\) は多項式のまま区間に入れる。\(I,J\) の \(t\) 二階微分は分母 \(h_t^4\) の形で直接用いる。これらは打切り近似を含まない。

### 曲率成分

残る \(K=R(0)=0\) の成分は [nonlinear.hpp](nonlinear.hpp) で (H2)–(H3) を計算する。ここで \(R_x=-\int_0^x(q+v)D(v)\,dv,\ X=x(1+a)\) とする。
\[
 {\cal A}R_x=-wX D(x),\qquad
 {\cal C}R_x=-q(R_x+x^2 B_0)-w(q+X)D(x).
\]
後者は \(R_x+x^2B_0=-q\int_0^xD\) と \(D_f R(x)\) の式から出る。積分平均を微分すると、\({\cal C}\) では共通して \(-2q\) 倍を加え、\(D'\) に掛かる速度は次の通りである。両端の間の速度は一次補間する。

| 引数 | \({\cal A}\) | \({\cal C}\) における実効速度 |
|---|---|---|
| \(0\) | \(0\) | \(q\) |
| \(x\) | \(X\) | \(q+X\) |
| \(T\) | \(a x\) | \(a x\) |
| \(a\) | \(a\) | \(q(1-a)+a\) |

速度が非負なので \(D'\) の共通区間と速度の積分の積で正しく囲える。根での \(I,J\) は \(-\delta L_0,-L_0\)。\(I(0)=-R(a)/Z,\ J(0)=a B_0|_{x=a}\)。根での微分も上表に従う。
二階の \(t\) 微分と \(t=0\) での微分には [cell.hpp](../cell.hpp) の iu を使う。非根に必要な引数は全て [接頭評価](PREFIX.md) の範囲にある。係数区間を持つ3次までの包含の算術は [二階変分](../VARIATION.md) §4 と同じ。

## 4　平方完成と局所正定値

任意の実数 \(\lambda\) に対し \(h_*=p\lambda\) とし
\[
 l'=l-h_*(\epsilon-\rho)=\sum a_i L_i^* z_i,\qquad
 L_i^*=(1/(1-a_i)-\lambda/w_i)(1,1)
\]
とおく。すると (H1) の係数は
\[
\begin{aligned}
 A_{rr}&=J_{rr}-2h_* T_r+Ch h_*^2,\quad
 A_{ee}=J_{ee}+2h_* T_e+Ch h_*^2,\\
 A_{re}&=J_{re}+h_*(T_r-T_e)-Ch h_*^2,\\
 (t_r,t_e)&=(T_r-Ch h_*,T_e+Ch h_*),\quad
 (c_r,c_e)=(d_r-C h_*,d_e+C h_*).
\end{aligned}
\]
次の非正関数を使う。パラメータは各小箱で固定する。
\[
 \tau(s)=-\kappa s^3-L/(1+k_0s^2),\qquad \kappa,L,k_0\ge0.
\]
各段の局所項から
\(a[\tau(Z-r)\phi_i^2-\tau(q-r)\phi_{i-1}^2]\) を引く。引いた量の和は幅の増加順から
\(a_m\tau(A)\epsilon^2/Q^2+a_1 L\rho^2/r^2\) 以上。よって \(A_{rr},A_{ee}\) に順に \(pU L/r^2,\ pV\tau(A)/Q^2\) を足してよい。\(U,V\) は正規化した初幅・末幅の区間を使う。局所二次形式は
\[
 M_i=M_i^0-\begin{pmatrix}
  a\tau(Z-r)/Z^2&\tau(Z-r)/Z\\
  \tau(Z-r)/Z&(\tau(Z-r)-\tau(q-r))/a
 \end{pmatrix}.
\]
割差は代数的に \(a\) を消す。以下の二つの操作をした後で \(M_i>0,\ A_{rr}>0,\ S=A_{ee}-A_{re}^2/A_{rr}>0\) を確認する。

* **定量的な下限。** 証明する下限を \(c(\rho^2+\epsilon^2+\sum_i v_i^2)\) とする。
  \(A_{rr},A_{ee}\) からそれぞれ \(c\) を引き、局所行列の三成分から全て \(c\) を引く。これは \(v_i=x_i+y_i\) による。全ての検査で \(c=1\) とした。
* **端点と各段の交差項。** \(f(s)=p(\alpha_0+\alpha_1s+\alpha_2s^2)=pF(s)\) を用い
  \[
    \sum_i\left(f(q_i-r)\phi_i-f(q_{i-1}-r)\phi_{i-1}\right)
       =f(A)\epsilon/Q-f(0)\rho/r
  \]
  の左辺の \(2\epsilon\) 倍を交差項から引き、右辺の \(2\epsilon\) 倍を端点部分に足す。すなわち \(A_{re}\) には \(-p\alpha_0/r,\ A_{ee}\) には \(2pF(A)/Q\) を足す。
  \(s=q-r,\ t=Z-r\) とすると、以下の \(E_i\) には
  \[
   -\left(\frac{F(t)}{w_i Z},\frac{\alpha_1+\alpha_2(s+t)}{w_i}\right)
  \]
  を加える。これは \(\phi_i-\phi_{i-1}=x_i/Z,\ \phi_{i-1}=y_i/a_i\) より出る。

通常は端点を \(A_{rr}(\rho+g\epsilon)^2+S\epsilon^2\) に分ける。
[実装](energy.hpp) の square_off は、同じ箱内で固定した実数 \(g_0\) と \(0<b_0<A_{rr}\) について、
\[
 S_0=A_{ee}-b_0g_0^2-\frac{(A_{re}-b_0g_0)^2}{A_{rr}-b_0}>0
\]
も区間で確認できれば、代わりに \(b_0(\rho+g_0\epsilon)^2+S_0\epsilon^2\) を下界とする場合がある。差は係数 \(A_{rr}-b_0>0\) の完全平方である。この場合は以下の \(A_{rr},S,g\) を全て \(b_0,S_0,g_0\) に置き換える。候補の選び方は下界の正しさに影響しない。

\(\|R\|_i^2=R M_i^{-1}R^\top,\ g=A_{re}/A_{rr}\) と書き、
\[
 \begin{aligned}
 R_i&=t_r L_i^*+c_r B_i,\qquad E_i=t_e L_i^*+c_e B_i+Y_i-\left(\frac{F(t)}{w_i Z},\frac{\alpha_1+\alpha_2(s+t)}{w_i}\right),\\
 J_*&=\sum a_i^2(\|R_i\|_i^2/A_{rr}+\|E_i-g R_i\|_i^2/S),\\
 B_*&=2C\sqrt{\left(\sum a_i^2\|L_i^*\|_i^2\right)
                     \left(\sum a_i^2\|B_i\|_i^2\right)},\quad
 \zeta_i=\sqrt{z_i^\top M_i z_i}.
 \end{aligned}
\]
端点部分を \(\rho+g\epsilon,\epsilon\) で平方完成したときの損失は Cauchy により \(J_*\sum\zeta_i^2\) 以下。\(Ch(l')^2\) を捨てても \(2C l'\sum a_i B_i z_i\) の絶対値は \(B_*\sum\zeta_i^2\) 以下である。

## 5　順序を残した伝播上限

\(V_i(\Theta)\) を \(R_\Theta(0)\) の係数 \(V_{ri}\) と、\(|D_\Theta|\le1,\ R_\Theta(0)=0\) のときの範囲 \(V_{di}\) に分ける。\(L_i\) に対しては \(X_{ri}=Z L_i'(0)-L_i(0),\ X_{di}=-L_i''\) を使う。いずれも二成分で、ノルムを取るときは許される全引数・係数について上限にする。

段 \(j<i\) からの寄与を、\(s=q-r\) として
\[
 e^s |R_{\hat\theta^{(j)}}(0)|\le r_j\zeta_j,\qquad
 e^{2s}|D_{\hat\theta^{(j)}}|\le d_j\zeta_j
\]
で囲う。右辺の係数は段ごとに更新する。\(j\) を固定した同次更新は
\[
 \binom{r_j}{d_j}\leftarrow
 \begin{pmatrix}1&a b_*\\a y_*&1+a d_*\end{pmatrix}\binom{r_j}{d_j},\quad
 b_*=(q+a/2)e^{-s},\quad
 c_*=\frac{2a f(\sigma)}{q Z},\quad
 y_*=c_* e^{s+2a},\quad d_*=c_*a(q+a/2)e^{2a}.
\]
実際 \(R^+(0)=(1-a)R(a)\) と \(e^a(1-a)\le1\)、[曲率更新](PREFIX.md) (P2) を絶対値に使う。最後の源には
\(|R(a(1-t))|\le |R(0)|+a(q+a/2)\sup|D|\)
を使えばよい。新しい列は
\[
 (r_i,d_i)=a(e^{s+a}\|X_{ri}\|_i,e^{2(s+a)}\|X_{di}\|_i).
\]

[causal.hpp](causal.hpp) は各列の代わりに
\(F=(\sum r_j^2,\sum r_j d_j,\sum d_j^2)^\top\)
の3成分だけを保存する。上の行列の作用と新しい列からの増分を \(a(MF+v)\) と書くと、\(M,v\) は非負。実装の rate の最初の3行は \(M\) の列、4行目は \(v\)。実際の段の中で \(F\) を一次補間すれば各成分は非減少で、導関数は \(M F(\mathrm{left})+v\le M F+v\)。
区画長を \(\Delta\)、その区画を通り得る全段からの上限を \(M^+,v^+\) とすれば
\[
 F_{\rm right}\le F_{\rm left}+\Delta v^++\Delta M^+ F_{\rm right}.
\]
従って \(d=\|\Delta M^+\|_\infty<1\) なら、\(u=F_{\rm left}+\Delta v^+\) に
\(\sum_{h=0}^5(\Delta M^+)^h\) を作用させ、
\(\|(\Delta M^+)^6 u\|_\infty/(1-d)\) を各成分に足せば区画中の任意の \(F\) を囲える。

\(x=e^{-s}\|V_{ri}\|_i,\ y=e^{-2s}\|V_{di}\|_i\) とおき
\(j<i\) に対して \(B_{ij}=a_i(x r_j+y d_j)\) とする。対角と上三角は0とする。残る交差項の絶対値は
\[
 \zeta^\top(B+B^\top)\zeta\le
 \underbrace{\sqrt{2\sum_i a_i^2(x^2 F_1+2xy F_2+y^2 F_3)}}_{C_*}
                 \sum_i\zeta_i^2 .
\]
右辺の \(F\) は各段の直前である。厳密下三角なので対称化後の Frobenius ノルムの二乗には係数2だけが付く。実装では左端のある区画の終了時点の \(F\) で上から抑える。

## 6　最終判定

非負の和 \(\sum a_i^2 v_i\) は [区画による上界](../TAIL.md) §2 の方法で評価する。双対ノルムの二つの平方完成式を交差させる。すべての区間と許される幅に対して
\[
       M_i>0,\qquad A_{rr}>0,\quad S>0,\qquad
       {\rm score}=1-J_*-B_*-C_*>0
\]
なら \(T_K''\ge c(\rho^2+\epsilon^2+\sum v_i^2)+{\rm score}\sum \zeta_i^2>c(\rho^2+\epsilon^2+\sum v_i^2)\) が任意の非零方向で成立する。実際、全ての \(z_i=0\) なら \(y_1=a_1\rho/r=0\) と \(v_i=x_i+y_i=0\) で方向は零になる。線分が通る \(r,A,p\) の小箱ごとに補助パラメータを替えてよい。微分しているのは常に同じ \(T_K\) である。


[区画ごとの実装](atlas.hpp) では \((\kappa,L,k_0,\lambda)\) をログの params の順に記す。\((\alpha_0,\alpha_1,\alpha_2)\) は \((1.34,.52,4)\) の二進値で固定。[経路による実装](pathcover.hpp) ではこれら3定数も順に後ろに加える。どれも任意の二進値でよい。det は \(\det M_i/((M_i)_{11}(M_i)_{22})\) の下限を全ての局所検査について取ったもの。score とともに、この下限の符号は表示前の区間で検査する。
