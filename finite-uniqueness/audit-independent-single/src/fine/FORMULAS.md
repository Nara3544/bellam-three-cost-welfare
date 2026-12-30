# 係数と微分の閉じた式

[二階微分の分離](EXPANSION.md) で得た連続極限を解く。以下の記号はこの補論内で使う。端点 \(r,Q=r+L\)、位置 \(q\in[r,Q]\)、\(C=(1+r)e^L,\ d=C-1-Q\)。\(z\) は木の一世代に掛ける数である。ハットは \(z^0,z^1,z^2\) の係数を加えることを表す。積については積を作ってからこの操作をする。

## 1　積分表示

\[
 \begin{aligned}
 l(q)&=\log(Q/q),\qquad E=e^{-L},\\
 I(q)&=e^q\int_q^Q e^{-s}\frac{ds}{s},
 &I_2(q)&=e^{2q}\int_q^Qe^{-2s}\frac{ds}{s},\\
 W(q)&=e^{-q}\int_r^q e^s\frac{ds}{s},
 &M_2(r,Q)&=\int_{r<t<s<Q}\frac{1-e^{t-s}}{st}\,dt\,ds .
 \end{aligned}
\]
紛らわしい箇所では \(I(q,Q)\) などと両端を明示する。\(q\) による微分は \(I'=I-1/q,\ I_2'=2I_2-1/q,\ W'=1/q-W\)。

世代の印を外した \(z=1\) では (E4) の解は
\[
 \begin{aligned}
 M(q)&=(1+Q)I(q)+e^{q-Q},&J(q)&=1+Q-qM(q),\\
 Z(q)&=M(q)-J(q),&R(q)&=e^{2(q-Q)}-2Z(q)+2(1+Q)I_2(q).
 \end{aligned}                                                             \tag{F1}
\]
ここで \(R(q)\) は \(t^2\) への作用で、残差の記号とは別である。(E4) に代入すればよい。一方、(E4) を \(z\) で展開すれば
\[
 \begin{aligned}
 M(q;z)&=1+z\,l(q)+z^2 M_2(q,Q)+O(z^3),\\
 J(q;z)&=1+z(l(q)-I(q))+O(z^2),\\
 R(q;z)&=1+z(l(q)-2I(q)+I_2(q))+O(z^2).
 \end{aligned}                                                             \tag{F2}
\]
実際 \(M_2(q,Q)=\int_q^Q(l(t)-I(t))\,dt/t\)。

(E3) の初期値と非同次項に同次作用を施すと
\[
 u(Q;z)+p(Q;z)=-d M(r;z)+z\kappa\int_r^Q J(q;z)dq.
\]
この右辺を使い、\(z=1\) での値と、2次までの和はそれぞれ
\[
 \begin{aligned}
 T_c&=1+Q+dM(r)-\kappa G,
 &G&=(r-1)(M(r)-1)+(1+Q)l(r)-L,\\
 \widehat T_c&=1+Q+d\widehat M-\kappa\widehat G,
 &\widehat G&=2L-(1+r)l(r)+I(r),\\
 &&\widehat M&=1+l(r)+M_2(r,Q).
 \end{aligned}                                                             \tag{F3}
\]
\(G,\widehat G\) は下端 \(r\) で微分して \(-J(r),-(1+l(r)-I(r))\) が得られ、\(r=Q\) で0である。

## 2　位置に依存する係数

\(U=qp-u,\ \mathcal A=p'\) とおく。\(z=1\) のとき \(U'=\kappa q-U\) なので
\[
 \begin{aligned}
 U(q)&=\kappa(q-1)+(d+\kappa(1-r))e^{r-q},\quad
 \mathcal A(q)=\kappa-U(q)/q,\\
 u(Q)&=\{Q(\kappa G-d M(r))-U(Q)\}/(1+Q),\\
 H_0&=M(r)-1+\kappa+u(Q)/Q .
 \end{aligned}
\]
他方 \(z^0\) では \(U=d,\ u=-d,\ p=\mathcal A=0\) となる。\(z^1\) の係数に添字1を付けて
\[
 \begin{aligned}
 p_1(q)&=\kappa(1-e^{r-q})-d W(q),&
 u_1(q)&=\kappa(q-r)-d\log(q/r)-p_1(q),\\
 U_1(q)&=qp_1(q)-u_1(q),&
 \mathcal A_1(q)&=\kappa-d/q-p_1(q),\\
 H_1&=\widehat M-1+\kappa+\{u_1(Q)-d\}/Q,&
 f(q)&=d+U_1(q)+d(l(q)-3I(q)+2I_2(q)).
 \end{aligned}
\]
これらと (F1), (F2) を (E5) に代入する。\(e=U(q)/q\) と略記すれば、位置の係数と一次導関数は
\[
 \begin{aligned}
 h&= H_0+(\kappa-e)Z+\frac{U}{q^2}(2R-J),\\
 \frac{q h'}2&=eZ+(\kappa+e)(R-J)-\frac{U}{q^2}(2R-J),\\
 \widehat h&= H_1+\mathcal A_1 I+\frac f{q^2},\\
 \frac{q\widehat h'}2&=\frac{d(2I_2-I)}q-\frac f{q^2}.
 \end{aligned}                                                             \tag{F4}
\]
微分には \(U'=q\mathcal A,\ U_1'=q\mathcal A_1,\ Z'=Z-J/q,\ f'=q\mathcal A_1+d(4I_2-3I)\) を用いた。[compare.hpp](compare.hpp) はこの式を使う。[core.hpp](core.hpp) の pair は、整理前の積の微分から別に求める。ともに \(h-\beta\widehat h\) の対数微分を取る際には、先に分子同士と分母同士の線形結合を作る。

## 3　端点の2次行列

一時的に \(r,Q\) を独立変数とし、\(P=e^{Q-r}\) とおく。\((\sigma,w,\psi)\) に
\[
 (1,\widehat M,\widehat G)\quad\text{または}\quad
 (1-\beta,M(r)-\beta\widehat M,G-\beta\widehat G)
\]
を取る。\(F=\sigma(1+Q)+dw-\kappa\psi\) の微分を計算する。\(\psi_r=rw_r\) と \(d_r=-rP,\ d_Q=C-1\) より
\[
 \begin{aligned}
 F_r&=-rPw+(d-\kappa r)w_r,\\
 F_Q&=\sigma+(C-1)w+dw_Q-\kappa\psi_Q,\\
 F_{rr}&=(r-1)Pw+(-2rP-\kappa)w_r+(d-\kappa r)w_{rr},\\
 F_{rQ}&=-rP(w+w_Q)+(C-1)w_r+(d-\kappa r)w_{rQ},\\
 F_{QQ}&=Cw+2(C-1)w_Q+dw_{QQ}-\kappa\psi_{QQ}.
 \end{aligned}
\]
元の \((\lambda_0,L)\) の直線では、\(\dot r=(1+r)v_0,\ \dot Q=\dot r+V,\ \ddot r=\ddot Q=\dot r^2/(1+r)\)。従って二階微分の正定値は、可逆な変数変換により次の行列で判定できる。
\[
 \begin{pmatrix}F_{rr}+(F_r+F_Q)/(1+r)&F_{rQ}\\
                 F_{rQ}&F_{QQ}\end{pmatrix}.                               \tag{F5}
\]
[end.hpp](end.hpp) における各微分を以下に示す。\(M=M(r),\ \lambda=l(r),\ I=I(r),\ W=W(Q)\) とする。
\[
 \begin{array}{ll}
 M_r=M-(1+Q)/r,&M_Q=I+E/Q,\\
 M_{rr}=M_r+(1+Q)/r^2,&M_{QQ}=-E/Q^2,\quad M_{rQ}=M_Q-1/r,\\
 \widehat M_r=-(1+\lambda-I)/r,&\widehat M_Q=(1+\lambda-W)/Q,\\
 \widehat M_{rr}=(I-\widehat M_r)/r,&\widehat M_{QQ}=(W-\widehat M_Q)/Q,\quad
                      \widehat M_{rQ}=(E-1)/(rQ),\\
 G_Q=(r-1)M_Q+\lambda+1/Q,&G_{QQ}=(r-1)M_{QQ}+1/Q-1/Q^2,\\
 \widehat G_Q=2+(E-1-r)/Q,&\widehat G_{QQ}=(1+r-(1+Q)E)/Q^2 .
 \end{array}
\]
全て (F3) と \(M_2\) の積分の端点微分から従う。
