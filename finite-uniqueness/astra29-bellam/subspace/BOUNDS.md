# 前後の段数によらない評価

[定理58](PROOF.md) の (F8),(F9) から、各段の行列の下界を構成する。記号は同所のもの。途中の幅が0でも、以下の分数は連続延長する。

## 1　総量

\(x=L-A,\ I(r,A,x)=(1+r)e^{A+x}-1-r-A\) とする。\(I\) は対象領域で三変数それぞれについて非減少である。\(F=\chi(v)/v\) はべき級数より増加する。先行段の幅は \(a\) 以下、後続段の幅は \(\min(.31,l)\) 以下。従って
\[
 x_-=(Q-q)F(a),\quad x_+=\min\{M,(s+a)F(a)+lF(\min(.31,l))\},
 \qquad I(r,A,x_-)\le d\le I(r,A,x_+).
\]
\(M\) 内の対数による上限は、\(I\) に入れるとちょうど \(4.36r\) になる。

## 2　前側

先行段の各 \(h<i\) について
\[
 \delta_h=a_h/q_h,\quad v_h=P_{i-1}/P_h,\quad z_h=1-v_h,\quad p_h=q-q_h,\quad
 d_h=1-\delta_h z_h,\qquad
 k_0=\frac{\min(a,s)}{r+\min(a,s)} .
\]
従って \(\delta_h\le k_0<.95\)。[式 (S1) 後](../chain/SPLIT.md) の展開は
\[
 B-1=\sum\frac{\delta_h z_h}{d_h},\qquad
 J=\sum\frac{\delta_h v_h}{d_h^2},\qquad
 c_h=\frac{\delta_h^2 v_h^2}{d_h^3},\qquad
 \kappa_h=\frac{\delta_h v_h}{d_h}\le k_0.
\]
\(P=P_{i-1}\) は次の区間に入る。
\[
 x_{\rm pre}=\min\{s F(a),B_{\rm free}\},\quad
 P_-=\max(1-s,e^{-s-x_{\rm pre}}),\quad P_+=e^{-s},\qquad
 P_-\le P\le P_+.
\]
最初の下限は積と和の不等式から、他は \(\sum_{h<i}\chi(a_h)\le x_{\rm pre}\) から出る。
\(z=1-P_-\) とおくと \(z_h\le z\le 1-e^{-1.1}<.7\)。実際、\(x_{\rm pre}\le M-(Q-q)F(a)\) かつ \(M\le 1.1-A\)。

\[
 \ell=\log(q/r),\quad \Lambda=\sum_{h<i}\delta_h,\quad
 \sigma=\ell-\Lambda,\qquad g=q\Lambda-s=\sum_{h<i}\delta_h p_h .
\]
\(\Lambda\le\ell\) であり
\[
 \Lambda\ge\Lambda_-=\max\left\{
 \frac{\ell k_0}{-\log(1-k_0)},\ \log\frac{q+a}{r+a},\ \frac{s}{q}\right\}.            \tag{F11}
\]
最初の項は \(-\log(1-v)/v\) が増加すること、二つ目は
\(\int_{q_{h-1}}^{q_h}du/(u+a)\le a_h/q_h\) から出る。三つ目は \(q_h\le q\) による。\(\sigma\in[0,\ell-\Lambda_-]\) を使う。
\(v+v/(1-v)\ge-2\log(1-v)\) は係数比較で成り立つ。これを \(\delta_h\) に適用し \(B_h(0)\ge1\) を使うと
\[
 \sum_{h\le i}h_h B_h(0)\ge\ell+\sigma+aB/q.                                      \tag{F12}
\]
ここで \(h_h=a_h/q_{h-1}\)。

\(B,J,T\) の両側には
\[
 \begin{gathered}
 (1-s/2)g\le B-1\le \frac g{1-k_0 z},\qquad
 \Lambda-g\le J\le \ell-\beta\sigma-\tau g,\qquad
 0\le T\le \nu\sigma,\\
 \nu=2\quad(3z\le2),\qquad \nu=9/4\quad(\text{その他}).
 \end{gathered}                                                                       \tag{F13}
\]
実際 \(p_h(1-s/2)\le1-e^{-p_h}\le z_h\le p_h\) だから \(B\) の両側と \(J\) の下側が出る。さらに \(v_h\le d_h\) なので \(c_h\le\delta_h^2/(1-\delta_h z)\)。\(z\le 2/3\) なら \(z^n\le2/(n+2)\)、\(z\le .7\) なら \(z^n\le(9/4)/(n+2)\) が全ての \(n\ge0\) で成り立つ。後者は \(n=0,1\) を直接見て、以後 \((n+2)/(n+3)\ge3/4\) を使う。\(\sigma=\sum\chi(\delta_h)\) なので係数比較で \(T\) の評価を得る。安全側に \(\nu=9/4\) を早めに使ってもよい。

### \(J\) の上側

\(s\le W\) となる行を一つ選ぶ。

| \(W\) | \(\beta\) | \(\tau\) |
|---:|---:|---:|
| .40 | .48 | .50 |
| .63 | .28 | .50 |
| .83 | .10 | .50 |
| 1.10 | .04 | .25 |

\(u=\delta_h,\ v=z_h\) とする。各項で
\[
 (1-\beta)\chi(u)/u+v-\tau p_h
       -uv(1-v)(2-uv)/(1-uv)^2\ge0                                                 \tag{F14}
\]
を示せばよい。実際、\(u\) 倍して足すと (F13) の \(J\) の上側との差になる。\(0\le v\le1-e^{-W-.074}\) であり、\(v>0\) なら \(p_h/v\le\min(W/v,-\log(1-v)/v)\)。\(v=0\) なら \(p_h=0\)。

[2変数の検査](lead.cpp) はこの長方形と \(0\le u\le .95\) を覆う。\(A_0=\chi(u)/u^2\) の下側には \(2\) 次から \(15\) 次までの和を使い、下端が .1 より大きい箱では下端での直接評価に替える。ここで実装内の A は下端だけを使い、上端を \(A_0\) の上界とは扱わない。\(p_h/v\) の上側は \(1+v/[2(1-v)]\) で始め、使える場合は \(W/v\) と \(-\log(1-v)/v\) で詰める。\(D=(1-v)(2-uv)/(1-uv)^2,\ f=1-\tau p_h/v\) とすると、\(f\ge0,\ (1-\beta)A_0-vD\ge0\) で十分。必要な場合は \(u(1-\beta)A_0+v(f-uD)\) 全体で下から判定する。[集計](../logs/subspace.txt) の先頭行がこの4行の合計である。

## 3　後ろ側

末段でなければ \(l\ge a\)。\(m_0=\min(.31,l,\sqrt{2(M-\chi(a))})\) は全後続幅の上限である。\(h\ge0\) に対し
\[
 f(h)=\frac{(1+h)(h-\log(1+h))}{h^2}
 =\int_0^1\frac{v(1+h)}{1+vh}\,dv
\]
は非減少で \(1/2\le f(h)\le1\)。任意の \(f(m_0/Z)\) の上界 \(\bar f\ge1/2\) を使って
\[
 H_0=\log(Q/Z)+a I_*/2,\qquad
 H_1=\min(l/Z,\log(Q/Z)+m_0\bar f I_*),\qquad H_0\le H\le H_1.                       \tag{F15}
\]
実際 \(h_j-\log(1+h_j)=f(h_j)a_j(1/p_j-1/q_j)\) であるから、\(a\le a_j\le m_0\) と望遠和で従う。ここで \(p_j=q_{j-1}\)。また
\[
 \begin{gathered}
 0\le p_j-Z\le l-a,\qquad 1-e^{-(p_j-Z)}\le t_j\le p_j-Z,\\
 0\le t_j\le T_*=\min(l-a,1-e^{-(l-a)-M+\chi(a)}),\\
 S=\lambda(l-ZH),\qquad
 (1-e^{-(l-a)})/(l-a)\le\lambda\le1.                                                 \tag{F16}
 \end{gathered}
\]
\(T_*\) では積の対数に入る余剰の和が \(M-\chi(a)\) 以下であることを使った。最後は \(\sum_{j>i}h_j(p_j-Z)=l-ZH\) と \((1-e^{-v})/v\) の単調性による。\(l=a\) の場合は \(\lambda=1\) としてよい。箱内の \(l-a\) の上限を \(\lambda\) の下端に使ってもよい。なお \(H\in[H_0,H_1]\) 全体で \(0\le S\le H\)。後者は \(\log(Q/Z)\ge 2l/(2Z+l)\ge l/(Z+1)\) から従う。

### (F9) の導出

(F8) に対し次を使う。
\[
 \begin{aligned}
 B_j(0)&\ge B+J(a+b t_j)+\delta t_j,\\
 \frac{V_j(0)}{p_j}&\ge K\left(1-\frac{p_j-r}2\right)+\frac{d(B+Ja)}{p_j},\\
 {\cal D}^2 V_i(1-bu_j)&\ge -b u_j [KP+d(J+T R_*)],\\
 qt_j/(Z-at_j)^2&\le D_* t_j .
 \end{aligned}
\]
一行目は \(B_i(a+bt_j)\ge B+J(a+bt_j)\)、\(g_i(t_j)\ge\delta t_j\)、他の項の非負性による。二行目は \(P_{j-1}\le e^{-(p_j-r)}\le 1-(p_j-r)+(p_j-r)^2/2\)。三行目では \({\cal D}^2V=(1-t)^2V''-(1-t)V'\) の正の側を捨てる。\(ct^2/(1-\kappa t)\) の微分が \(ctw(1+w),\ w=1/(1-\kappa t)\) であり、\(a+bt_j\le Y_*\) である。
これらに \(h_j\) を掛けて足し
\[
 \sum_{j>i} h_j/p_j\ge I_*,\qquad
 \sum_{j>i} h_j(p_j-r)=l-rH,\qquad I_*-1/q=-1/Q-\delta/q
\]
と (F12) を用いると (F9) が得られる。

### 有理関数の和を4点にする

\(G_*={\cal G}(0)\) とすると (S6) から
\[
 \frac{{\cal G}(v)-G_*}v=
 \frac{c_0+c_1 v+c_2 v^2+c_3 v^3}{(1-\delta v)^3}
\]
となる。この節の \(c_j\) は行列。展開を [多項式の微分](poly.py) で行い [係数](coeff.inc) を再生成する。\(Z^2 E_g,Z^2 G_g,H_g\) に対し、\(\delta=a/Z,\ u=(1-\delta v)^{-1}\) を変数としている。微分 \(Z(\partial_a-{\cal D})\) は \((v,Z,\delta,u)\) を
\[
 (-Z(1-v),\,Z,\,1-\delta,\,[v(1-\delta)-Z(1-v)\delta]u^2)
\]
に移す。\(X,Y\) がそれぞれ \(Z^{-2}, Z^{-1}\) を含むことも微分してから共通分母を払う。

\(0\le v\le T_*\) で \(w=v/T_*\) とし、分母・分子をそれぞれ \(\binom 3j w^j(1-w)^{3-j}\) で展開する。分母の各係数は \((1-\delta T_*)^j>0\)。従って比は4個の行列
\[
 G_j=(1-\delta T_*)^{-j}\sum_{k=0}^j
       \frac{\binom jk}{\binom 3k}T_*^k c_k,\qquad j=0,1,2,3                             \tag{F17}
\]
の凸結合。ここで (F17) の添字0の点は \(c_0\) であり、冒頭の定数項 \({\cal G}(0)\) とは別である。\(T_*=0\) では全て \(c_0\)。各 \(v=t_j\) の比を重み \(h_j t_j\) で足すと、\(\sum_{j>i}h_j{\cal G}(t_j)=H{\cal G}(0)+S G\) で \(G\) は同じ凸包に入る。共通の4点なので後続段の個数に依存しない。

