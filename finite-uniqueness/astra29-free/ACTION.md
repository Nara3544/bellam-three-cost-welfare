# 連続式との差を正の各段の費用に分ける

[MODEL](MODEL.md) の記号を使う。$K$ の試験点による上限を $k_+$ と書く。ここでの $\kappa$ は最小値そのものでも、それ以上の $k_+$ でもよい。最小点では $T_\kappa\le0$, $d<\kappa r$ である。

## 1. 連続式と厳密な残差

$$
 X=\sum_i X(a_i),\quad X(a)=-\log(1-a)-a,\quad B_2=\sum_i a_i^2,\quad
 C_0=(1+r)e^A,\quad d_c=C_0-S,\quad C=C_0 e^X.
$$
以下の関数は $Q$ にも依存する。
$$
 H(x)=e^{x-Q}+S\int_x^Q e^{x-y}\frac{dy}{y},\quad
 g(x)=S-xH(x),\quad
 U_c=\int_r^Q g=S\log(Q/r)+1-Q+(r-1)H(r).
$$
$H'=H-S/x=-g/x$, $g'=g-H$, $g(Q)=H(Q)=1$。$g''>0$ は $xg''=S(1+x)-x(2+x)H$ が $Q$ で 1、零点があればそこで導関数が $-2S/(x(2+x))<0$ であることから分かる。よって $g'\le0$、$g\ge1$、$H\ge1$。また
$$
 H_Q=\frac{H+e^{x-Q}/Q}{S}=:Z_c>0,\quad
 (Z_c)_x=Z_c-1/x,\quad H_{QQ}=-e^{x-Q}/Q^2.
$$
$Z_c=e^{x-Q}/Q+\int_x^Q e^{x-y}dy/y$ は $[1/Q,1/x]$ 内の重み付き平均。従って $g_Q=1-xZ_c\ge0$。

$F_\kappa=S+d_cH(r)-\kappa U_c$ とおく。各段で
$$
\begin{aligned}
 D_i&=\int_q^z (g(x)-g(z))\,dx,\\
 E_i&=(1-a)H(z)+Sa/z+a^2/(qz)-H(q),\\
 Y_i&=(a/z)^2\mu_i^n\frac{t^2}{1-(a/z)t},\\
 W_0&=d,\qquad W_i=(1-a)W_{i-1}+\kappa az.
\end{aligned}
$$
$e_i=h_i-H(q_i)$ とすれば $e_m=0,\ e_{i-1}=(1-a)e_i+E_i+Y_i$。この式を $W_{i-1}$ 倍して足すと、**いかなる段数でも**
$$
 T_\kappa=F_\kappa+(C-C_0)H(r)
           +\sum_i\{\kappa D_i+W_{i-1}(E_i+Y_i)\}.
 \tag{10}
$$
$D_i,Y_i\ge0$ である。$E_i$ には
$$
 E_i=\frac{a^2}{qz}-\int_0^a v H''(q+v)\,dv
 =\frac{a^2}{qz}-S\left(\log(z/q)-a/z\right)+\int_0^a\frac{v g(q+v)}{q+v}\,dv
$$
が成り立つ。$\phi(w)=((1+w)\log(1+w)-w)/w^2=\int_0^1(1-s)/(1+ws)\,ds\le1/2$ とおくと、括弧は $a^2\phi(a/q)/(qz)$ である。最後の積分は $a^2/(2z)$ 以上なので
$$
 E_i\ge\frac{a^2(1-Q+q)}{2qz}\ge0\qquad(A\le1).
$$
従って $A\le1$ の任意の正の階段で $T_\kappa>F_\kappa$。ここにはハザード順序も活性化も不要である。

特に最小点で $F_\kappa\le0$。$X\ge m X(A/m)$ の級数を第 5 次で切り、$e^X-1$ の正項を第 3 次まで採用できる。また
$$
 X\le\log\left(1+\min\left\{-\frac{F_\kappa}{C_0H(r)},\frac{\kappa r-d_c}{C_0}\right\}\right).
 \tag{11}
$$
prelude.cpp は (9) 上で $\kappa=4.0378$ に対し $F_\kappa>0$ を独立に検査する。これで全段数 $m\ge7$ のオッズ下界を得る。scalars.hpp は $F$ の直算と中心からの一次の平均値評価を交差させている。後者の偏導関数は
$$
 F_r=(\kappa-d_c/r)g(r)-re^A H(r),\quad
 F_Q=1+(C_0-1)H(r)+d_c Z_c(r)
       -\kappa[\log(Q/r)+1/Q+(r-1)Z_c(r)] .
$$

## 2. 各段の費用を積分で下から押さえる

以下では $d_c\le\kappa r$ を使う。$B(x)=\kappa(x-1)+(d_c+\kappa(1-r))e^{r-x}$ とすると $B'=\kappa x-B$, $B(r)=d_c$。段の更新の差は
$$
 (1-a)B(q)+\kappa az-B(z)
 =a^2\left[\kappa-(d_c+\kappa(1-r))e^{r-q}\psi(a)\right],
 \qquad \psi(a)=\frac{e^{-a}-1+a}{a^2}\in[0,1/2].
 \tag{12}
$$
よって $W_i\ge B(q_i)\ge0$。$\ell(x)=1/x^2-H''(x)/2=(1-Q+xg(x))/(2x^2)$ とし、
$$
 \lambda(x)=\frac{C_0H(r)-\kappa g'(x)}2+B(x)\ell(x).
$$
$Q\le1$ なら $\lambda\ge C_0H(r)/2$。段費用 $L_i=C_0H(r)X(a)+\kappa D_i+B(q)E_i$ は $x=q+v,\ \Delta=B(x)-B(q)$ として
$$
 L_i-a\int_q^z\lambda
 =\int_0^a v(a-v)\left[
 C_0H(r)\frac{2-v}{(1-v)^2}
 -\tfrac12(\kappa g''(x)+B(q)H'''(x))
 -(2\Delta/v+B'(x))\ell(x)-\Delta\ell'(x)\right]dv.
 \tag{13}
$$
実際、$X(a)-a^2/2$ は二階微分が $a(2-a)/(1-a)^2$ で初期値と一階微分が 0。$D_i=-\int_0^a v g'(x)dv$、$E_i=a\int_q^z x^{-2}dx-\int_0^a v H''(x)dv$ に部分積分を施す。最後の項は $f=\Delta\ell$ に対する $a\int_0^a f=\int_0^a v(a-v)(2f/v+f')$ である。

## 3. 三変数の検算

$J=C_0H(r)/\kappa$, $\beta=(1-r+d_c/\kappa)e^r$ と置く。metric.cpp が次の各行で、$x\in[r,Q], 0\le v\le\min(x-r,.36)$ に対して、$\sqrt\lambda$ の減少・凸性および (13) の角括弧 $\ge6\kappa c$ を検査する。

| $Q$ | $r$ 下限 | $\beta$ 下限 | $J$ 下限 | $c$ |
|---|---:|---:|---:|---:|
| .40〜.89 | .022 | 1.019 | .97 | −.155 |
| .45〜.83 | .029 | 1.026 | 1.13 | −.025 |
| .50〜.75 | .042 | 1.03 | 1.13 | .02 |
| .54〜.71 | .047 | 1.037 | 1.22 | .075 |

$w=\beta e^{-x}, L=(1-Q+Sx)/x^2$ とすれば
$$
 f=2\lambda/\kappa=J-S+(2-w)H+(x-1+w)L,\qquad
 f_\beta=e^{-x}(L-H).
$$
モード 0 は下限での $f$ と $f_\beta$ それぞれについて $f>0,f'<0,2ff''-(f')^2>0$ を検査する。一般の $\sqrt f$ は下限での平方根、非負の定数倍の $\sqrt{f_\beta}$、定数からなるベクトルのユークリッドノルム。各成分が非負、減少、凸なので同じ性質を持つ。モード 1 は (13) の角括弧を $\kappa$ で割った式を両下限で検査する。$H'''<0,\ell>0,2\ell+v\ell'>0$ も検査し、$\Delta/(v\kappa)=1-w(e^v-1)/v$ を使うと $\beta,J$ を増やしても悪化しない。

## 4. 段の位置と長さの評価

該当行の $c$ と $a\le a_*\le.36$ から $L_i\ge a\int_q^z\lambda+\kappa c a^3$。$c<0$ なら $\omega=1+2ca_*/J$、それ以外は $\omega=1$ とし、$x_0\le m X(A/m)$ を (11) の下の多項式評価とする。$e^X-1\ge X+X^2/2$ より
$$
 \omega\sum_i a_i\int_{q_{i-1}}^{q_i}\lambda
 \le -F_\kappa-C_0H(r)x_0^2/2-\kappa \max(c,0) A^3/m^2.
 \tag{14}
$$
右辺を $\omega$ で割った値を $U$ と書く。$I_i=\int_{q_{i-1}}^{q_i}\sqrt\lambda$、$I=\sum I_i$ とすると
$$
 \sum I_i^2\le U,\quad
 B_2\le U/\lambda(Q),\quad
 \left|\sum_{j\le i} I_j-\frac{i I}m\right|
 \le I\sqrt{(m U/I^2-1)\frac im(1-\frac im)}.
 \tag{15}
$$
第 3 式は、和が 0 の列 $I_j-I/m$ と、指示ベクトルから平均を引いた列との Cauchy の不等式である。任意の 1 段にも同じ評価が使える。従って $a_i\sqrt{\lambda(q_i)}\le I_i\le(I+\sqrt{(m-1)(mU-I^2)})/m$。さらに $0<\tau<\lambda(Q)$ とすれば
$$
 \tau B_2\le U-\left(\int_r^Q\sqrt{\lambda-\tau}\right)^2/m .
$$
ここでは減少性による右端和を使う。$\int\sqrt\lambda$ に対しては中点和が下限、台形和が上限。$\kappa=k_+$ での $T_{k_+}=(K-k_+)G$ と $G\ge A$ から、$K\ge k_++(F_{k_+}+\omega I^2/m)/A$ も必要である。

region.cpp は (9) から始める。各段数帯 $m_1\le m\le m_2$ に対し上界は $m_1$ の試験点、下限評価は $m_2$ で行う。$I_i$ の列に 0 を追加しても二乗和が変わらないので (15) の 1 段の上界にも $m_2$ が使える。無限帯は $B_2\le-F_{k_+}/(\omega\lambda(Q))$ だけを使う。まず (11) で $X<X(.36)$ を確認してから metric.cpp の評価を使う。各場合とも段の順序は仮定していない。得られる共通制約は
$$
 .04\le r\le .18,\quad Q<.75,\quad A\le.64,\quad
 a_i\le.23,\quad .022<d/\kappa_{\min}\le r,\quad B_2/2<r.
 \tag{16}
$$
最終の 2 条件は $d/k_+$ の下限と、同一の端点区画の $r$ と $B_2$ の比較で確認する。
