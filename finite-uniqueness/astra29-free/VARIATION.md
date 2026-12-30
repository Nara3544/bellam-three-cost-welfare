# 接頭列の変化を差し引いた一階・二階変分

[MODEL](MODEL.md) の (1) の作用を $\mathcal A$ と書く。$\mathcal A^0$ は $\kappa=0$ の斉次部分である。$\kappa$ は微分中に動かさない。$q_i$ を独立座標に取り、直線方向を
$$
 \eta_i=\dot q_i,\quad \rho=\eta_0,\quad Y=\eta_m,\quad
 w_i=\dot a_i=\eta_i-\eta_{i-1},\qquad b_i=a_i\eta_{i-1}/q_{i-1}
$$
とする。以下 $b_i$ は変分の座標である。$h=h_0,\ \sigma=\kappa-d/r$ とし
$$
 V=\dot{\log C}=Y-\frac r{1+r}\rho+Z,\quad Z=\sum_i\frac{a_iw_i}{1-a_i},\quad
 D=\dot d=CV-Y,
 \qquad \ddot C=C\left(V^2-\frac{\rho^2}{(1+r)^2}+\sum_i\frac{w_i^2}{(1-a_i)^2}\right).
$$

## 1. 二つの局所関数

$F_qU=(1-t)U'(t)+tN(0)$。これは $a=0$ から 1 段伸ばしたときの微分である。次の演算は入力の変化を補い、出力側の $F$ を差し引く。
$$
 \nabla_a B=\partial_a B-F_z B,\qquad
 \nabla_q B=\partial_q B+B F_q-F_z B.
$$
アフィン作用素は $(U,\kappa)$ を列とし、$\mathcal A$ の第 2 出力は $\kappa$、$F$ や微分した作用素の第 2 出力は 0 として線形に読む。特に $\nabla_q$ の $BF_q$ は入力を $F_qU$ に、比較係数を 0 に替えた値である。$\partial_a F_z=\partial_q F_z$、入力側への右作用と出力側への左作用は可換、$F_q$ は $a$ に依存しない。従って二つの演算は可換である。
$$
 K_i=-\nabla_a\mathcal A/a,\quad L_i=-\nabla_q\mathcal A/a^2,
 \qquad \nabla_q K_i=2L_i+a\nabla_a L_i. \tag{20}
$$
添字付き $K_i$ はオッズ $K$ とは異なる関数で、以下では直前の $U$ への作用を省略する。

$\widehat U_i=\dot U_i-\eta_i F_{q_i}U_i$, $\widetilde U_i=\dot{\widehat U}_i-\eta_i F_{q_i}^0\widehat U_i$ と置く。段の直前を省略し、直後に $+$ を付ける。積の微分と (20) から
$$
\begin{aligned}
 \widehat U^+ &=\mathcal A^0\widehat U-a(K_i w_i+q L_i b_i),\\
 \widetilde U^+&=\mathcal A^0\widetilde U-2a(K_i^0\widehat U\,w_i+qL_i^0\widehat U\,b_i)\\
 &\quad -(K_i+a\nabla_a K_i)w_i^2-2q\nabla_qK_i\,w_i b_i-q^2\nabla_qL_i\,b_i^2 .
\end{aligned} \tag{21}
$$
初期値は $\widehat U_0=-D-t\sigma\rho$ と
$\widetilde U_0=-\ddot C+(1-t)\sigma\rho^2+t(2\rho D/r-d\rho^2/r^2)$。
終端 $t=1$ の微分を戻すと
$$
 T_\kappa'=Y(1-\kappa-U_m(0)/Q)-\widehat U_m(1),\quad
 T_\kappa''=-\widetilde U_m(1)-2Y\widehat U_m(0)/Q-Y^2R_m(0)/Q^2.
$$

## 2. 停留条件

$$
 B_i^R=\frac{Ch}{1-a}+\mu_i K_i,\qquad B_i^L=B_i^R-a\mu_i L_i .
$$
(21) 第 1 行を重み (2) で足す。$\Delta=U_m(1)/S-U_m(0)/Q$ とすると $T_\kappa=0$ の停留点では
$$
 \begin{aligned}
 J_0 &=(\kappa-d/r)(1+M_0)-Chr/(1+r),\\
 J_{i-1}&=a_i B_i^L,\qquad J_i=a_i B_i^R\qquad (1\le i\le m),\\
 J_m&=\kappa-\Delta-(C-1)h.
 \end{aligned} \tag{22}
$$
すなわち内部節点ごとに左右の $J_i$ が一致し、両端は表示の値と一致する。$T_\kappa=0$ は $U_m(1)=S$ に使った。特に $(z-r)J_i-(q-r)J_{i-1}$ の和から
$$
 A J_m=\sum_i a_i^2\left[B_i^R+(q-r)\mu_iL_i\right]. \tag{23}
$$

## 3. 二階変分の本体

$R_i(t)=(q_i+t)U_i'(t)-U_i(t)$、$P_i(t)=-U_i''(t)$ とする。$P_i(t)$ はこの文脈では曲率である。
$$
 E_i^*=Ch/(1-a)^2+\mu_i(K_i+a\nabla_aK_i),\quad
 G_i^*=q\mu_i(\nabla_q K_i),\quad H_i^*=q^2\mu_i(\nabla_q L_i).
$$
$\mathcal M_i$ を成分 $E_i^*,G_i^*,H_i^*$ の対称 2 行 2 列行列とし、$x_i=(w_i,b_i)^T$ と書く。(21) 第 2 行を足すと
$$
\begin{aligned}
 T_\kappa''={}&Ch\{V^2-\rho^2/(1+r)^2\}
      +(S-rh)(d\rho^2/r^2-2\rho D/r)
      -[(1+r)h-S]\sigma\rho^2\\
 &-Y^2 R_m(0)/Q^2+2Y\,\mathcal T
   +\sum_i\left[x_i^T\mathcal M_i x_i+
      2a\,\mu_i(K_i^0\widehat U\,w_i+qL_i^0\widehat U\,b_i)\right],
 \qquad \mathcal T=-\widehat U_m(0)/Q .
\end{aligned} \tag{24}
$$
(24) は $T=0$ も停留性も仮定していない。最小点間の線分上の評価に使える。

$\delta_i=q_i\widehat U_i'(0)-\widehat U_i(0),\ P_i^*=-\widehat U_i''$ とし、
$$
 r_i=(K_i(0)-zK_i'(0),\ q[L_i(0)-zL_i'(0)]),\qquad
 d_i=(K_i'(0),qL_i'(0)),\qquad p_i(t)=(K_i''(t),qL_i''(t)).
$$
右辺の $p_i$ はここでは導関数の対である。初期値 $\delta_0=D-r\sigma\rho,P_0^*=0$。式 (17), (21) から
$$
\begin{aligned}
 \delta_i&=(1-a)\left(\delta_{i-1}-\int_0^a(q+t)P_{i-1}^*(t)\,dt\right)+a r_i x_i,\\
 P_i^*(t)&=(1-a)^2P_{i-1}^*(y)
  +\frac{2a^2 z}{u^3}\left(\delta_{i-1}-\int_0^v(q+t')P_{i-1}^*(t')\,dt'\right)
  +\frac{a^3 t}{u}P_{i-1}^*(v)+a p_i(t)x_i.
\end{aligned} \tag{25}
$$
$Z_m^*=1/Q,\quad Z_{i-1}^*=(1-a)Z_i^*+a/z$ とおくと $1/Q\le Z_{i-1}^*\le1/z$。従って
$$
 \mathcal T=\sigma\rho+Z_0^*\delta_0+
 \sum_i\left\{a(d_i+Z_i^* r_i)x_i+\int_0^a[1-Z_{i-1}^*(q+t)]P_{i-1}^*(t)dt\right\}. \tag{26}
$$
実際 $\widehat U_i'(0)$ の更新は前の値から $\int_0^a P^*$、$a(\delta-\int_0^a(q+t)P^*)/z$、$a d_i x_i$ を引いたもの。$Z_i^*\delta_i-\widehat U_i'(0)$ を望遠和にすればよい。積分の重みは非負である。

## 4. 各局所関数と微分を曲率の平均だけで評価する

$s=1-t,v=as,y=v+t,u=q+v$ とする。(1) の直接微分で、割線記号を使うと
$$
\begin{aligned}
 K_i&=s(N(v)-U'(y))+t^2[N]_{v,a}-(1+a)stN'(v),\\
 L_i&=s^2[N]_{0,v}+t([N]_{0,a}-N'(v))/a-st(\kappa-v[N]_{0,v})/u.
\end{aligned}
$$
数値的な引き算を避けるため、直前の $P=-U''$ に対し
$$
 A_* = a^{-2}\int_0^v l P(l) dl,\quad B_* = a^{-2}\int_v^a(a-l)P(l)dl,\quad I_* = \int_v^y P(l)dl
$$
を使う。$R_v=R(0)-\int_0^v(q+l)P(l)dl$。上の割線を $[N]_{0,v}=R_v/(qu)+a^2 A_* /(vq)$、$[N]_{v,a}=R_v/(uz)-a B_* /(tz)$ 等に直すと
$$
\begin{aligned}
 K_i&=\kappa s+R_v\left(\frac{t^2}{uz}-\frac{s(z+t)}{u^2}\right)+s I_*-a t B_*/z,\\
 L_i&=R_v\frac{s^2z+t(1-2t+a t^2/z)}{qu^2}
       -\kappa st/u+(v+tz/u) A_*/q-tB_*/z .
\end{aligned} \tag{27}
$$
特に $K_i(0)=\kappa-R(a)/z$, $L_i(0)=K_i(1)=R(0)/(qz)-a B_*(1)/z$, $L_i(1)=-R(0)/(q^2z)-B_*(1)/z$。$(K_i^0,qL_i^0)\widehat U$ には (27) の $\kappa,R(0),P$ を順に $0,\delta,P^*$ へ替える。

$D_a=\partial_a-s\partial_t$, $D_q=\partial_q-s\partial_t+$ 入力を $F_qU$ へ動かす微分、とする。$K_i,L_i$ に対して $\nabla_a B=D_aB-t B(0)/z$、$\nabla_q B=D_qB-t B(0)/z$。hessian.hpp の J は $aD_a,qD_q$ を伝える。$\langle P\rangle$ は示した区間での平均、$\overline{P'}_A,\overline{P'}_B$ は $A_*,B_*$ と同じ重みを総質量 1 にした平均とする。必要な規則は
$$
\begin{aligned}
 D_a R_v &=-(1+a)s u P(v),&
 D_q R_v &=q\kappa-R(0)+q\int_0^v P-uP(v),\\
 D_a I_* &=vP(y)-(1+a)sP(v),&
 D_q I_* &=-I_*-P(v),\\
 aD_a B_* &=t\langle P\rangle_{[v,a]}-t(1+a)s P(v)-2 B_* ,&
 D_q B_* &=-tP(v)+(1-a)t^2\overline{P'}_B/2,\\
 &&D_q A_* &=s^2\overline{P'}_A/2 .
\end{aligned}
$$
$D_a A_*$ は使わない。入力曲率への作用は $P\mapsto(1-t)P'-2P$ なので、積分の微分と部分積分で各式を得る。$t=1$ は別に閉形式を用い、例えば $K_i(1)+a\nabla_a K_i(1)=R(a)/z^2-aK_i(0)/z$ である。

J2 が伝える $t$ 微分は
$$
\begin{aligned}
 R_v'&=a u P(v),& R_v''&=-a^2(P(v)+uP'(v)),\\
 I_*'&=(1-a)P(y)+aP(v),& I_*''&=(1-a)^2P'(y)-a^2 P'(v),\\
 A_*'&=-sP(v),& A_*''&=P(v)+vP'(v),\\
 B_*'&=tP(v),& B_*''&=P(v)-atP'(v).
\end{aligned}
$$
これらの評価では $P,P'$ の区間が $v,y,[0,a]$ 全体を含めば足りる。根以外での $\mu_i^n$ の積分は $c+d t+e t^2$ の区間係数に閉じて計算する。3 次以上は $t\in[0,T_i]$ を使って $t^2$ の係数に含める。係数が $t$ ごとに違っても正測度により $c(h_i-1)+d M_i+e V_i$ に入る。例えば $z/u=1+(a/z)t+a^2 t^2/(zu)$。medium.hpp の Poly と hessian.hpp の local がこの計算である。
