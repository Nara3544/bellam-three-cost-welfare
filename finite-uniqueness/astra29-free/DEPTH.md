# 点数制限の次数を上げたときの減衰定数

[POLYNOMIAL](POLYNOMIAL.md) の (P10) によって $m^s\ll N\ll m^{s+1}$ で $N(\Gamma_{m+1,N}-\gamma_{m+1})\to B_s$ となる。$B_0$ も (B1) の定数で定めた。

## 1. 任意の固定次数の後で次数を大きくした極限

[SUPPORT](SUPPORT.md) の深さに合わせ $d=s+1$ とする。**先に $s$ を固定して $m,N$ の極限を取る。** その後 $d\to\infty$ とすると
$$
 \boxed{\quad
  B_{d-1}=\mathcal A\,\frac{\exp(\chi d)}{d^{3d}}
                   \left(1+O\left(\frac1d\right)\right),\qquad
  \begin{aligned}
   \mathcal A&=.01933814716735632218631690\ldots,\\
   \chi&=1.10631674065366583984904139\ldots .
  \end{aligned}
 \quad} \tag{P32}
$$
表示の数に $10^{-26}$ を足した値が各上限。従って (Q1) の $\exp(O(d))$ がこの順の極限ではどのような指数と前因子になるかも分かる。$d$ と $m$ を同時に大きくしたときの一様な誤差項までは仮定しない。$\chi$ は [ONE-LESS](ONE-LESS.md) の全く異なる領域の対数補正とは異なる。

## 2. 順序付き積分を変換する

費用位置を $y$ と書く。[PRICES](PRICES.md) の (W19) の $x$ 座標と $r,Q,K_*,C,H_0,R,G_0$ を使う。積分の位置は $a<y_0<\cdots<y_s<T$ とする。
$$
 \begin{aligned}
 p_0(y)&=\sqrt{N_*'(y)E_*(y)},\qquad
 p_1(y)=\sqrt{\nu_{*L}'(y)},\qquad
 q(y)=\frac{\sqrt{F_*(y)/E_*(y)}}{1-y},\\
 Z_s&=\int p_0(y_0)p_1(y_s)
           \prod_{i=0}^{s-1}\big(q(y_i)\sqrt{y_{i+1}-y_i}\big)\,
                         dy_0\cdots dy_s.
 \end{aligned}\tag{P33}
$$
これは (P13) の $J$ の積分を最後に展開し、$E_*(y_0)$ を分子と分母に掛けた形に等しい。$s=0$ でも (C4) により成立する。

$u(y)=\int_a^y q(t)^{2/3}dt$ と置く。$E_*=x/C$、$F_*=1/(C(1-y))$ だから
$$
 u(y)=\tfrac32(x^{2/3}-r^{2/3}),\quad
 \zeta=u(T)=\tfrac32(Q^{2/3}-r^{2/3}),\quad
 p(u)=\frac{dy}{du}=x^{1/3}(1-y).
$$
$0\le u<v\le\zeta$ で、$p$ が滑らかで正であることから一様に
$$
 \sqrt{\frac{y(v)-y(u)}{p(u)(v-u)}}
   =\left(\frac{p(v)}{p(u)}\right)^{1/4}\exp(O((v-u)^2)).
$$
これは両辺の対数の 1 次係数が $p'(u)/(4p(u))$ で一致することによる。$q(y(u))p(u)^{3/2}=1$。積を取ると $p$ の比は両端だけになり、$u_i=u(y_i)$、$h_i=u_{i+1}-u_i$ に対して、積分の密度は
$$
 p_0(a)p_1(T)p(\zeta)^{5/4}p(0)^{-1/4}
 \left(1+O\left(u_0+\zeta-u_s+\sum h_i^2\right)\right)
                                  \prod_{i=0}^{s-1}h_i^{1/2}.
$$
指数の中の誤差は $s$ によらず有界なのでこの乗法表示が使える。

最後の積だけの積分は Dirichlet 積分により
$$
 \frac{\Gamma(3/2)^s\,\zeta^{1+3s/2}}
          {\Gamma(2+3s/2)} .
$$
両側の余りの長さのパラメータが各 1、内部の $s$ 間隔は各 $3/2$ である。規格化すると両端の長さの期待値は各 $\zeta/(2+3s/2)$、内部の各二乗の期待値は $\zeta^2(3/2)(5/2)/[(2+3s/2)(3+3s/2)]$。従って相対誤差は $O(1/s)$ である。

$Z_s^2/(2D_*)$ に戻し、$\Gamma(3/2)=\sqrt\pi/2$、$s=d-1$、
$\Gamma(3d/2+1/2)^2\sim2\pi(3d/2)^{3d}e^{-3d}$ を使う。Stirling の誤差も相対 $O(1/d)$ である。これで (P32) の式は
$$
 \chi=3+\log\left(\frac\pi4(2\zeta/3)^3\right),\qquad
 \mathcal A=\frac{[p_0(a)p_1(T)]^2}{2D_*}
        p(\zeta)^2\sqrt{\frac{p(\zeta)}{p(0)}}\,
                   \frac{2}{\pi^2\zeta}.
$$
[depth.py](limit/depth.py) では (W19) と $R(r)=d_c/K_*, G_0(Q)=1$ を代入して囲う。

## 3. 有限の各係数を一次元の級数で囲う

多重積分 (P33) の計算を次の一次元の再帰に替える。$L=Q-r$、$U_c$ は (C4) の後の連続な総損失の尺度変換値とする。
$$
 \begin{aligned}
 a(u)&=\sqrt{\frac{R(Q-u)}{Q-u}},\quad
 b_0(u)=\sqrt{\frac{G_0(Q-u)}{Q-u}},\quad
 h(z)=\sqrt{\frac{e^{-z}-e^{-2z}}{z}},\\
 b_s(u)&=(Q-u)^{-1/2}\int_0^1
         t^{1/2}(1-t)^{3(s-1)/2}h(ut)b_{s-1}(u(1-t))\,dt,\\
 W_s&=\int_0^L a(u)b_s(u)u^{3s/2}du,\qquad
 B_s=\frac{K_*W_s^2}{2(1+K_*)^2 U_c}.
 \end{aligned}\tag{P34}
$$
ここでの $a(u)$ は関数で、費用下端 $a$ とは別である。(P33) で $dy=(1-y)dx$ を使うと、各差から $\sqrt{1-e^{-(x_{i+1}-x_i)}}$ が出る。両端の $(1-y)$ の比の平方根による因子 $e^{-(x_s-x_0)/2}$ を各差に配ると $\sqrt{x_{i+1}-x_i}\,h(x_{i+1}-x_i)$ になる。$u=Q-x$ とし、次の差を $ut$ として内側から積分して $u^{3s/2}$ を出せば上式となる。$Z_s=\sqrt{g/(C H_0)} W_s$ を用いた。

### 解析性と余項

以下の閉円板 $|u|\le b=.635$ は $Q$ に届かない。

- $R(x)=x-1+W e^{-x}$、$W=(1-r+d_c/K_*)e^r>1$ は $|Q-x|<Q$ に零点を持たない。実数では最小値が $\log W>0$。$x=\alpha+i\beta$、$0<|\beta|<Q$ で零点なら虚部を使って $\alpha=1-\beta\cot\beta\le\beta^2/2$ を得る。実際 $\beta\cot\beta\ge\cos\beta$。すると $|Q-x|^2=Q^2-2Q\alpha+\alpha^2+\beta^2>Q^2$ で矛盾する。
- $G_0(Q-u)=\sum g_j u^j$、$H(Q-u)=\sum h_j u^j$ は $|u|<Q$ で解析的である。$g_0=h_0=1$、$(j+1)g_{j+1}=h_j-g_j$、$Q(j+1)h_{j+1}=g_j+j h_j$。全て $h_j\ge g_j\ge0$ である。帰納段階では $h_{j+1}-g_{j+1}$ の符号は $(1+Q)g_j+(j-Q)h_j$ の符号で分かる。従って $|G_0(Q-u)-1|\le G_0(Q-b)-1< Q$。最後は $G_0(x)=S-xH(x)$ と $Q-b>0$ から従う。これで平方根も解析的である。
- $h(z)$ は $z=0$ を 1 として除去可能であり、二乗の他の零点は $2\pi i$ の非零整数倍。$|z|\le b$ では $h(z)^2=\int_1^2 e^{-zt}dt$ を使って $|h(z)|\le e^b<2$。
- $Q-b>.005$ なので $|(Q-u)^{-1/2}|<15$。$|R(Q-u)|\le1-Q+b+w_0(Q)e^b<3$ より $|a|\le32$、$|b_0|\le20$。再帰中の重みの積分は $1/(1+3(s-1)/2)\le1/s$ 以下である。よって $|a b_s|\le 32\cdot20\cdot 30^s/s!$。

$w=u/b$ で $a b_s$ を展開し、$n$ 次まで積分する。Cauchy の係数評価から切捨て誤差は
$$
 \frac{32\cdot20\cdot30^s}{s!}\,
 L^{1+3s/2}\frac{(L/b)^{n+1}}
   {(1-L/b)(n+2+3s/2)}
$$
以下。これは次数を上げたときの数値変化を使わない誤差評価である。

### 再現

~~~sh
python3 -B limit/depth.py
~~~

[depth.py](limit/depth.py) は $n=1152$、224 ビットの二進小数区間で計算する。$h$ と $b_{s-1}$ の係数の積には (P34) で
$$
 \operatorname{Beta}\big(i+3/2,\ j+1+3(s-1)/2\big)
$$
を掛ける。初期値 $\operatorname{Beta}(3/2,1)=2/3,\ \operatorname{Beta}(3/2,1/2)=\pi/2$ と各変数を一つ増やす再帰だけを使う。$\pi=16\arctan(1/5)-4\arctan(1/239)$ は交代級数の 88 項と次項上限で囲う。平方根の係数は二乗して係数を合わせる。立方根は整数の二分法で両端から挟む。

[区間ログ](results/depth.log) に $s=0$ から $12$ までを記録した。例えば、表示のために桁を短くすると
$$
 \begin{aligned}
 B_0&=.06372525115655624865946\ldots,\\
 B_1&=.00230820995933201068858\ldots,\\
 B_2&=.00002163589501399513501\ldots,\\
 B_3&=.00000007662436188899490\ldots .
 \end{aligned}
$$
$B_0$ は [BUYER-RATE](BUYER-RATE.md) で別の実積分の Taylor 包囲を用いた (B1) の区間に入ることも確認する。

**別の数値積分による照合。** [depth_check.py](limit/depth_check.py) は (P33) の費用座標の多重積分を、各段で $y_{i+1}=y_i+(T-y_i)\sin^2(\pi t/2)$ として Gauss–Legendre 積分する。区間証明に使った級数もベータ関数の再帰も使わない。最初の 4 個の係数について、32 点での各相対差は $10^{-14}$ 以下であった。[計算ログ](results/depth-check.log) には 18 点での差も残した。浮動小数点による検算であり、区間の保証は (P34) の計算だけによる。
