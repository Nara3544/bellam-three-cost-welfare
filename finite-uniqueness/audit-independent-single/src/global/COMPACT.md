# 内点停留解の一様な有界性

以下は最適性、試験階段との比較、幅の順序を一切仮定しない。段数は \(m\ge1\)、任意の内点停留解で \(K=\mathcal K\)。[BASE](../BASE.md) §§1–4 の記号と \(0<b=d/K<r\)、[SCALAR](../SCALAR.md) §3 の正測度を使う。目的はオッズに制約を課す前に有限な初期箱を得ること。

## 1　全座標をずらす方向

\(n_i=M_i/K,\ B_i=W_i/K+b\) とする。ここでの \(B_i\) は接頭部の和であり、SCALAR の三次モーメントとは異なる。(B1)–(B2) より
\[
 1-b/r\le n_i(x)\le 1+p_i,\qquad
 0\le B_i(x)\le p_i x+(p_i^2-\sum_{j\le i}a_j^2)/2\le(p_i+x)^2/2 .
\]
\(y_j=a_j(1-x),\,l_j=q_{j-1}+y_j\) とする。 \(\lambda_j=\delta_1+\nu_j\) は第 \(j\) 段直後の正汎関数である。
\[
 G=\sum_j\lambda_j(a_jx),\quad H=\sum_j\lambda_j(a_jx/l_j),
 \qquad U=\sum_j\lambda_j(a_jx/l_j^2).
\]
最初の二式は各行の \(K\) の源と同次部による質量増加を足したもの。全ての幅を固定し \(r\) を動かす。初期行の変化は \(-d_r\)、各行でその前の行を固定したときの分母の微分による増分は \(K a_j x(b-B_{j-1}(y_j))/l_j^2\)。よって \(T_K\) の微分が0という条件は
\[
 L=\frac{G+AH/K}{1+r}
   =\frac{C(1+H)/(1+r)-H}{K}
   =\sum_j\lambda_j\left(\frac{a_jx(b-B_{j-1}(y_j))}{l_j^2}\right).            \tag{C1}
\]
従って
\[
 L\le bU\le L+G/2,\qquad
 \max\left\{\frac{H^2}G,\frac A{rQ}\right\}\le U\le H/r.
\]
下限にはコーシーの不等式と、根だけで \(1/z^2\) の左長方形和になることを使った。\(L\le bH/r\) を整理すると
\[
 r\le H[1-(1+A)P],\qquad r^2\le A\min(1,A^2).
 \tag{C2}
\]
最後は \(rH\le A,\ P\ge1-A\)。また
\[
 dH^2\le G\{P^{-1}+C/2+H(P^{-1}-1+d/2)\}.                                \tag{C3}
\]

## 2　最大幅と最後の幅

\(t=\max_j a_j\) とする。(B1) の各 \(g_j=a_j-z_j,\ z_j=(1-x)a_jP_i/P_j\) について \(g_j/(1-z_j)\le a_j\) である。[BASE](../BASE.md) §4 の微分の下限から
\[
 B_i'(x)=\sum_{j\le i}\frac{a_jP_i}{P_j}(n_{j-1}(z_j)-g_j n_{j-1}'(z_j))
 \le(1+t)p_i .
\]
よって \(n_i(x)+xn_i'(x)\le1+(1+t)p_i\)。実際、1を除いた量は
\(x B_i'(x)/(q_i+x)+q_i(B_i(x)-b)/(q_i+x)^2\) である。

第 \(i\) 段の幅 \(a=a_i\) を動かす。\(p=p_{i-1},\ q=r+p,\ Z=q+a,\ S=Q-Z\)。後の全ての分母の変化を含めると
\[
\begin{aligned}
 \frac{G+(Q+a)H/K}{1-a}
  ={}&\lambda_i((1-x)B_{i-1}'(x+y_i)+x(n_{i-1}(y_i)+y_i n_{i-1}'(y_i)))\\
    &+\sum_{j>i}\lambda_j(a_j x(b-B_{j-1}(y_j))/l_j^2) .
\end{aligned}                                                            \tag{C4}
\]
初期行と \(Q\) の変化は合わせて \(((1+H) C/(1-a)-H)/K\)。右辺は根を分ければ
\[
 \le 1+\frac{p^2-\sum_{j<i}a_j^2-2b}{2q}
       +E_i+\big((1+t)p+b/Z\big)H_i,\qquad ZH_i+E_i=S.                       \tag{C5}
\]
特に \(a=t\ge1/2\) と仮定すると \(b\le r\le(1+t)(r+t)^2\) より
\((1+t)p+b/Z\le(1+t)Z\)。従って
\(A/(1-t)<1+(1+t)(A-t)\)、すなわち
\(t^3\le At^2<1-2t+t^3\) という矛盾が出る。よって **\(t<1/2\)**。

最後の幅 \(v=a_m\) では (C4) は
\[
 G+(Q+v)H/K=(1-v)n_{m-1}(0).                                               \tag{C6}
\]
右辺は \(1+A/2\) 以下、左辺は \(A\) を超えるので \(A<2\)。

## 3　ゼロに近い総和の排除

\(-\log(1-t)/t\) の増加性から \(1/P\le 4^A\)。\(A\le1/10\) と仮定すると (C2) より
\[
 r\le A^{3/2}<.032,\quad 1/P\le 1+1.5A,\quad C\le1.2,\quad
 A^2/2\le d\le.55 A,\quad G\le1.025 A.
\]
指数の不等式は凸性と \(1.15^{10}>4\) による。(C3) に代入して \(H^2\le4/A+4H\)、従って \(H\le3/\sqrt A\)。
\[
 \frac b r\le\frac QA(L+G/2)\le\frac QA G(1.5+AH/C)\le3.5A .
\]
(C6) の右辺は \((1-A)(1-3.5A)\ge.585\)、左辺は
\(1.025A(1+2.32AH)<.34\)。これは矛盾である。

## 4　まとめ

以上で \(1/10<A<2,\ r<1.5,\ Q<3.5,\ C<40,\ d>.005,\ G<3,\ C/d<901\)。
\[
 L/G+1/2\le1.5+A/d\le21.5,\qquad H^2\le64.5(901+H).
\]
最終式は \(bU\le L+G/2,\ b=G/(C/d+H)\) から従う。再び同じ不等式と \(U\ge A/(rQ)\) を使うと
\[
 H<300,\qquad r\ge\frac{A}{21.5\,Q(C/d+H)}>10^{-6},\qquad K<120400 .
\]
従って任意の段数で同じ有界な範囲から出発できる。各幅個別の下限はまだ用いない。
