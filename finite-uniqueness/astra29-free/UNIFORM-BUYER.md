# 最適売り手での、点数に依存しない買い手の安定性

[STABILITY](STABILITY.md) の (70) は近傍にある売り手にも適用できる。ここでは売り手を各 $k$ での**大域最悪売り手そのもの**に固定する。その代わり、定数の $k$ 依存と買い手の近さの制限を取り除く。

正費用の数 $m=k-1\ge7$ とし、[MODEL](MODEL.md) の尺度、すなわち最悪買い手 $\nu_*$ の最高価値を 1 とする。任意の買い手 $\nu$ に対し、最善厚生の期待値を $D=\int W(v)\,d\nu(v)$ とする。売り手は固定しているため尺度を変えない。$W_1$ は [STABILITY](STABILITY.md) の輸送距離である。

**定理。** 全ての $m\ge7$、全ての非負有限平均の買い手分布、全ての期待値が定義される買い手の同順位処理について
$$
 \boxed{\quad W_1(\nu,\nu_*)\le
    2^{28}D\,(\gamma^\tau(\nu)-\gamma_*)\quad}. \tag{80a}
$$
特に厚生比の超過が $1/512$ 以下なら $D\le2$ となる。逆に $\nu$ の平均は一般にはいくらでも大きくできるため、全ての $\nu$ に共通の評価では尺度を測る因子が必要になる。定数の最適化はしていない。

## 1. 一様な余裕

[BUYER](BUYER.md) の $s=s_0,\ell,T,\kappa,N$ を使う。$\lambda=1/(1+\kappa)$。$E(v)=\sum_i f_i(v-c_i)_+$、$W(v)=M_c+E(v)$。$g_i(v)=f_i(v-c_i)_+$。$\mathcal N=dN+(1-N(T))\delta_T$ は留保価格分布である。次の全てが段数によらない。
$$
 \begin{gathered}
 f_0>.47,\quad 1-T=1/C>.39,\quad E(\ell)>1/128,\quad E(s)>1/64,\\
 \rho_i=f_i/F_{i-1}=a_i/(1-a_i)<1/3,\qquad
 1-N(T)>1/256,\qquad N(s)>1/256,\\
 \frac{dN}{dv}>\frac1{512}\qquad(\ell<v<T\text{ の各費用区間内}).
 \end{gathered}\tag{80b}
$$
初めの 2 式は (16) の生存積の評価である。$E(\ell)=d/(\kappa C)>.022\cdot.39$、$E(s)=r/C\ge .04\cdot .47/1.18>1/64$、$a_i\le.23$。最適点での (8) と $1+M_0\le S$ から
$$
 \sigma=\kappa-d/r>Chr/((1+r)S)\ge r/S .
$$
従って $N(s)=\sigma/(1+\kappa)>.04/(1.75\cdot5.55)>1/256$。

[adverse の検査](results/adverse.log) より $U_m'(1)-1>.029$、$(1-f_0)\sigma<.82$。$U_m$ の凹性から $Q-U_m(0)\ge U_m'(1)-1$ なので $1-N(T)>.029/(Q(1+\kappa))$。[cone の検査](results/cone.log) の全 7 帯で (18) の $R_i(t)/d$ の下限は $.13$ より大きく、ここでは $1/8$ だけ使う。$N_i'(t)=R_i(t)/(q_i+t)^2$、$q_i+t\le Q<.75$、$dt/dv=(1+r)/P_i\ge1$、$d>.022\kappa,\ \kappa>4$ より $dN/dv>1/512$ である。最初の区間は $n(v)=\kappa-d/((1+r)v)$ を直接微分すれば同じ結論である。

さらに [BUYER §3](BUYER.md) の点ごとの損失から
$$
 \lambda W(v)-\int L(R,v)\,d\mathcal N(R)
 \ \ge\ \frac{a(v)}{256},\qquad
 a(v)=\begin{cases}
    (\ell-v)_+& v\le T,\\
    1-v&T<v\le1,\\
    v&v>1 .
 \end{cases}\tag{80c}
$$
左辺は低い価値で $\kappa f_0(\ell-v)_+/(1+\kappa)$。中間は $U_m$ の凹性により $.029(1-v)/(1+\kappa)$ 以上、それより上は $.18v/(1+\kappa)$ 以上である。

## 2. 釣合いのずれ

不利な処理で計算すれば十分である。$L_\nu(R)=\int L(R,v)d\nu(v)$、
$\epsilon=\lambda D-\inf_R L_\nu(R)=D(\gamma^--\gamma_*)$ と置く。(79),(80c) から
$$
 \int a(v)d\nu(v)\le256\epsilon,\quad
 \int |L_\nu-\lambda D|\,d\mathcal N\le2\epsilon,\quad
 \int (L_\nu-\lambda D)_+\,d\mathcal N\le\epsilon .
$$
$W(v)\le1$ が $v\le1$ で成立し、$v>1$ なら $W(v)=v$ だから $D\le1+256\epsilon$。これで小さい超過に対する $D$ の主張が得られる。

[STABILITY §6](STABILITY.md) の通り、$v\le T$ は $\max(\ell,v)$ へ、$v>T$ は 1 へ移し、得た測度を $\bar\nu$ とする。移動費は $256\epsilon$ 以下。$R\in[\ell,T]$ での損失の絶対差の積分は $2\int a\,d\nu$ 以下である。低い価値を $\ell$ に動かすときは、どちらも $R\ge\ell$ で不参加であり利得の差は $\ell-v$ 以下。$T<v\le1$ を動かすときは、$\sum_{i>0}|g_i(1)-g_i(v)|\le1-v$、各閾値の移動は $\rho_i(1-v)\le1-v$。$v>1$ のときは両損失が $[0,v]$ にある。$R=T$ での絶対差は $\int a\,d\nu$ 以下である。従って
$$
 \int_\ell^T|L_{\bar\nu}(R)-\lambda D|\,dR\le1536\epsilon,
 \qquad |L_{\bar\nu}(T)-\lambda D|\le768\epsilon.
$$

$\mu,\eta,\zeta=\mu-\eta$ を [STABILITY §6](STABILITY.md) の $\bar\nu$ から作る。$\mu$ の全質量は $L_{\bar\nu}(T)$。$\eta$ の全質量は $\int\sum_{i>0}g_i(v)d\bar\nu(v)$ であり、元の $R=0$ の損失から高々 $256\epsilon$ しか下がらない。元の $R\in(\ell,s)$ の各損失は、$\eta$ の全質量より高々 $256\epsilon$ だけ小さくなり得る。実際、$v\le1$ では各正順位は必ず漏れるか不参加であり、$v$ を移すことによる $\sum g_i$ の増加は $a(v)$ 以下、元の $v>1$ では移動後の損失全体を $v$ で押さえる。この区間の $\mathcal N$ 質量が $1/256$ より大きいので、正部分の積分を使うと
$$
 \lambda D-257\epsilon\le\eta([\ell,T])\le\lambda D+512\epsilon .
$$
従って $\eta$ の原子を除いて $L_{\bar\nu}(R)=\eta([\ell,T])+\zeta([\ell,R])$ となることから
$$
 |\zeta([\ell,T])|\le1280\epsilon,\qquad
 \int_\ell^T|\zeta([\ell,R])|\,dR\le2048\epsilon .\tag{80d}
$$


## 3. 逆に解くときに段数を消す

$[\ell,1]$ 上で $\operatorname{Lip}(\varphi)\le1$ とし、定数を引いて $\int\varphi\,d\nu_*=0$ とする。$\|\varphi\|_\infty\le1$ が成り立つ。次の関数を有限再帰で定める。
$$
 E(v)U(v)=\varphi(v)+\sum_{0<c_i<v}g_i(v)U(t_i(v)).\tag{80e}
$$
$U$ は区分ごとの Lipschitz 関数であり、$E$ が正、新しい項の係数は境界で 0 なので全体で Lipschitz である。木の全ての子を順に代入すると $E(1)U(1)$ は根の重みを 1 にした木での $\varphi$ の積分であり、$U(1)=0$ となる。

絶対値が最大の $v$ で $E(v)-\sum_{i>0}g_i(v)=f_0v\ge E(\ell)>1/128$ を使う。これで $\|U\|_\infty\le128$。二つの引数 $v<w$ の式を引き、$U(w)-U(v)$ に $E(w)$ を掛けた形にする。$E$ と $\sum_{i>0} g_i$ の増加は各々 $w-v$ 以下である。残る共通の項の引数差は $(w-v)/3$ 以下で、係数和は $E(w)$ 以下。従って
$$
 \operatorname{Lip}(U)\le128(1+2\cdot128)+\operatorname{Lip}(U)/3<\infty,
 \quad \operatorname{Lip}(U)<2^{16}.
$$
重みをすべて足し上げる前に、費用 0 の取引利得と閾値写像の傾きを使ったため、$m$ に依存する損失は生じない。

(80e) を $\bar\nu$ で積分し、$U(1)=0$ を使うと
$$
 \int\varphi\,d(\bar\nu-\nu_*)=\int U\,d\zeta .
$$
(80d) と部分積分から、右辺の絶対値は $(128\cdot1280+2^{16}\cdot2048)\epsilon$ 以下。最初の移動費 $256\epsilon$ を足しても $2^{28}\epsilon$ 未満の係数である。輸送距離の双対表示から (80a) を得る。

## 4. 固定売り手の下での点数制限への使い方

$\nu_*$ を高々 $N$ 点の確率分布で近似するときの輸送距離の下限を $e_N$ とする。$e_N\le1$ である。$D\le1+W_1(\nu,\nu_*)$ だから、任意の高々 $N$ 点の買い手について
$$
 \gamma^\tau(\nu)-\gamma_*
 \ \ge\ 2^{-28}\frac{W_1(\nu,\nu_*)}{1+W_1(\nu,\nu_*)}
 \ \ge\ 2^{-29}e_N . \tag{80f}
$$
逆向きには、$\nu_*$ からの **下方への移動** で高々 $N$ 点にまとめる平均費用を $b_N$ とする。必要ならさらに全価値を一律に微小量だけ下げて 0 で止めると [BUYER §5](BUYER.md) により、任意の同順位処理でどの留保価格の損失も移動費を超えては減らない。最善厚生は増えない。元の最善厚生は根の確率 $1/h$ 以上で、$h\le1+A/r<18$。従って厚生比の下限の超過は高々 $32 b_N$ である。移動費が元の最小損失を超える場合にも厚生比の上限 1 から成立する。この上界は $b_N=e_N$ を仮定しない。[SUPPORT](SUPPORT.md) で両者を別々に評価する。

