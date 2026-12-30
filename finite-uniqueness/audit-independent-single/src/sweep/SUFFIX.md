# 接尾測度の誤差を連続の段数変数で扱う

以下では \(p=1/m\) と書く。符号つき区間の計算は \(p=0\) まで閉じて行える。実際に量を定義するのは常に有限段、\(p>0\) である。ここでは [外側評価](../SCALAR.md) より鋭い結果を導く。判定する領域では \(0<r<Q\le1,\ 0<a_i<1\)。幅は増加順。すべての \(a_i\le\alpha,\ a_i/q_{i-1}\le\beta,\ x=\sum[-\log(1-a_i)-a_i]\) とする。

## 1　二つの終端と同一の比較関数

終点 \(B=q_n\)、終端測度を \(\delta_\ell\) とする。次の三通りを使う。

* \(n=m,\ \ell=1\) が通常の終端。
* \(n=m-1,\ \ell=0\) が最後の幅の微分に必要な終端。
* \(n=m,\ \ell=0\) を全体として \(1/Q\) 倍したものが、二次形式の交差項に必要な終端。

ひとまず倍率は1。\(b=B+\ell\)、段 \(i\) の直後まで [同次作用素](../RATIO.md) を逆にたどった測度を \(\lambda_i\) とする。\(h_i=\lambda_i(1)\)、\(\ell=1\) の場合だけ根を除いた測度を \(\nu_i=\lambda_i-\ell\delta_1\) とする。保存式と利得係数は
\[
 \lambda_i(t)=b-q_i h_i,\qquad E_i=\nu_i(t)=B-q_i h_i,\qquad
 G=\sum_{i=1}^n a_i(\ell+E_i),\qquad W_n(\ell)=KG-dh_0 .
\]
\(\nu_i\) の支持は \([0,1-\prod_{j=i+1}^n(1-a_j)]\)。後者の右端は
\(\tau_i=1-\exp(-(B-q_i)-x)\) 以下である。これは \(\ell=0\) では、毎回第1枝を取る引数が最大を与えることからも分かる。第2枝の引数は第1枝以下である。

比較関数を
\[
 h_c(z)=b\int_z^B\frac{e^{z-v}}v\,dv+e^{z-B},\quad
 e_c(z)=b-z h_c(z),\quad E_c=e_c-\ell,\quad Z_c=h_c-e_c,\quad
 G_c=(r-1)(h_c(r)-1)+b\log(B/r)-(B-r)
\]
と定める。ここで \(e_c\) は根を含む。微分して
\[
 h_c'=-e_c/z,\qquad e_c'=-Z_c,\qquad G_c=\int_r^B e_c(z)\,dz .
\]
\(1\le h_c\le B/z\) は \(1\) と \(B/z\) を方程式 \(-h'+h=b/z\) に入れて得る。上側は \(B/z\ge\ell\) による。よって \(0\le E_c\le B-z,\ Z_c\ge0\) で、\(h_c,e_c\) はともに非増加。通常の終端ではさらに \(Z_c\le (B-z)/z\le e_c/z\) なので \(Z_c\) も非増加である。

実装 [scaled.hpp](scaled.hpp) の HH は \(\ell=1\) の \(h_c\) を \(1+\text{hc}\)、\(\ell=0\) では \((B(1+\text{hc})+e^{z-B})/(1+B)\) で評価する。

## 2　局所誤差の等式

\(q=q_{i-1}, a=a_i,Z=q+a,t=a/Z\) とし、この節では積分変数を \(u\) とする。
\[
 T^*=\nu_i\!\left(\frac{u^2}{1-tu}\right),\qquad
 j=\int_0^1\frac{u(1-u)}{q+au}\,du,\qquad b_0(v)=\int_0^1 e^{-vw}\,dw .
\]
\(\xi_i=h_i-h_c(q_i)\) は初期値 \(\xi_n=0\) から
\[
\begin{aligned}
 \xi_{i-1}&=(1-a)\xi_i+\frac{a^2}{qZ}\delta_i,\\
 \delta_i&=\ell-\frac b2+ba j+(1-t)T^*
    +\int_0^1 u b_0(au)\frac{qZ}{q+au}
         \big[e_c(Z)+a(1-u)h_c(Z)\big]\,du .                              \tag{S1}
\end{aligned}
\]
実際、離散の一段は \((1-a)h_i+a\ell/q+aB/Z+(a/Z)^2 T^*\)。連続の一段は \(e^{-a}h_c(Z)+b\int_0^a e^{-v}/(q+v)\,dv\)。差を取り \(1-e^{-v}=v b_0(v)\) と
\[
 \frac{qZ}{a^2}(a/q-\log(Z/q))=\int_0^1\frac{uZ}{q+au}\,du=\frac12+aj
\]
を使えば (S1) を得る。通常の終端では \(\delta_i\ge0\)、したがって \(E_i\le E_c(Z)\)。ゼロ終端では \(\delta_i\ge-B/2\) より \(\xi_i\ge-B\alpha(1/Z-1/B)/2\)。従って \(E_i\le E_c(Z)+\alpha(B-Z)/2\)。

[panels.hpp](panels.hpp) は \(qZ/(q+au)\in[q,Z]\) と、次の包含を使う。
\[
\begin{split}
 Zj&\in 1/6+t/12+t^2[1/20,1/(20(1-t))],\\
 \int_0^1 u b_0(au)\,du&\in 1/2-a/6+[0,a^2/24],\\
 \int_0^1 u(1-u)b_0(au)\,du&\in 1/6-a/24+[0,a^2/120],\\
 \frac{E_i^2}{h_i-\ell}&\le T^*\le\frac{\tau_i E_i}{1-t\tau_i}.
\end{split}
\]
上から順に等比展開の剰余、\(1-v\le e^{-v}\le1-v+v^2/2\)、Cauchy の不等式と支持の評価である。測度がゼロならモーメントもゼロで、下限の割り算を省く。

## 3　積分として計算できる和

\(P_j=\prod_{h\le j}(1-a_h),\ w_i=ma_i\)、
\[
 \Psi_i=\sum_{j<i}a_jq_j\prod_{j<h<i}(1-a_h),\qquad
 D_i=\int_0^1 u Z_c(q+a u)\,du,\qquad J_i=\int_q^Z ds/s^2.
\]
(S1) を反復し、\(\int_q^Z(e_c(s)-e_c(Z))\,ds=a^2D_i\) を使うと
\[
 H^\#=m(h_0-h_c(r))=\sum_i w_i P_{i-1}\delta_i J_i,\qquad
 G^\#=m(G_c-G)=\sum_i w_i\big(\Psi_i\delta_i J_i+a_iD_i\big).                \tag{S2}
\]
根つきでは \(H^\#,G^\#\ge0\)。ゼロ終端では \(dH^\#+KG^\#\) を同じ和の中でまとめて評価する。
\[
 \psi(q)=q-1+(1-r)e^{r-q}\ \le\ \Psi_i\ \le\ \psi(q)+a_i(q-r).
\]
実際 \(\Psi_{i+1}=(1-a_i)\Psi_i+a_i Z\)。\(\psi\) の更新との差は \(a_i^2-(a_i+e^{-a_i}-1)(1-r)e^{r-q}\in[0,a_i^2]\) で、先行幅の二乗和は \(a_i(q-r)\) 以下。\(\psi\) は \(q-r\) と \(r\) の関数として各々非減少である。\(D_i\) は
\[
 \tfrac12\max(0,h_c(Z)-e_c(q))\le D_i\le\tfrac12(h_c(q)-e_c(Z))
\]
で囲う。\(X=mx\) も \(w_i(1/2+a_i/3+a_i^2[1/4,1/(4(1-a_i))])\) を長さ \(a_i\) にわたり積分して加える。

この計算は実際の段を列挙しない。各段の係数をその段の区間全体に置き、届き得るものを区画ごとに区間包にする。測度は \(ds/s^2\) と \(ds\) の二種類である。短い終端 \(B=Q-v\) の最後の区画は、その場所までの長さを区間で囲って積分する。

## 4　粗い評価

[quick.hpp](quick.hpp) で初期の絞り込みに使う。\(Y=B-r,\ L=\log(B/r),\ \tau=1-e^{-Y-x}\)、\(s\) を \(m\sum a_i^2/Y\) の上限とする。段を末尾から除いたとき、この加重平均は増えない。全段で \(s\) に \(ma_m,\ 2mx/A,\ (r+Q)\log(Q/r)/2\) の最小値を使える。\(j\le1/(6q),\ (1-t)T^*\le\tau E_i\) で、(S1) の最後の積分は \(b Z/2\) 以下。よって
\[
 \ell-b/2\le\delta_i\le F+bZ/2,\qquad
 F=\ell-b/2+b\beta/6+\tau J,\quad
 J=\begin{cases} E_c(r)&\ell=1,\\Y&\ell=0.\end{cases}
\]
従って
\[
 (\ell-b/2)_-\,sY/(rB)\le H^\#
 \le s\left[F_+ Y/(rB)+(1+\beta)b L/2\right].
\]
ここで \(v_-=\min(v,0)\)。[外側評価](../SCALAR.md) §3 の Chebyshev の不等式を使った。特に二次形式に必要なゼロ終端の正規化重量は、開始点を \(z\) として \(Y=Q-z\) とおき、
\[
 \frac{h_c(z)}Q+\frac{\alpha Y}{zQ}[-1/2,(-1/2+\beta/6+\tau Y/Q)_+]
       +[0,(1+\beta)\alpha\log(Q/z)/2]
\]
に入る。ここで \(h_c\) はゼロ終端のもの。

また \(0\le\Psi_i\le(1+\beta)(q^2-r^2)/2\) は積を1で抑えて右端和を積分に替えればよい。(S2) の \(G^\#\) の第1項は
\(s(1+\beta)Y[(\ell-b/2)_-,(F+bB/2)_+]/2\)
に入る。第2項は以下の上限を持つ。
\[
 \frac{s}2
 \begin{cases}
 E_c(r)+\alpha Z_c(r)&\ell=1,\\
 1-h_c(r)+B L+\alpha(h_c(r)-1)&\ell=0.
 \end{cases}
\]
順に \(D_i\le Z_c(q)/2,\ D_i\le h_c(q)/2\) を用い、減少関数 \(f\) には
\(\sum m a_i^2 f(q)\le s\sum a_i f(q)\le s(\int f+\alpha(f(r)-f(B)))\)
を使った。これらは正規化した未知数に \(p>0\) の下限を設けずに適用できる。

## 5　一様な二次モーメント比較

ここでは \(B=Q,\ell=1\) で開始点を \(z\) に移す。\(Y=Q-z,\ H_c=h_c-1,\ Z_c=H_c-E_c\) とする。非根二次モーメントの比較値を
\[
 {\cal T}(z)=\int_z^Q 2e^{-2(v-z)} E_c(v)\,dv
 =1+2Q+e^{-2Y}-2(1+z)h_c(z)
       +2(1+Q)e^{2z}\int_z^Q\frac{e^{-2s}}s\,ds
\]
とおく。右辺の等式は両者が \({\cal T}'=2({\cal T}-E_c),\ {\cal T}(Q)=0\) を満たすことから従う。\(0\le {\cal T}\le E_c\) で \(z\) について非増加。\(Q\) について非減少である。実際
\(z\partial_Q h_c(z)=z\int_z^Q e^{z-v}dv/v+(z/Q)e^{z-Q}\le1\)。
[second.hpp](second.hpp) は \(2s\) の指数積分の補正を \(\sum_{j\ge1}(-t)^j/(j\,j!)\) の24次までと剰余で囲う。\(0<t<2.1\) なので24次の係数に足す括弧は
\([-2.1/25^2,0]\subset[-.01,0]\)。端点が重なるときの下限には0を使う。

\(T_i=\nu_i(u^2)\) とし、\(R_i=\nu_i(u(1-u)^2/(Z-au))\in[0,E_i/Z]\) とする。[一括証明](../TAIL.md) §4 の更新から連続値を引くと
\[
\begin{aligned}
 T_{i-1}-{\cal T}(q)
   ={}&(1-a)^2(T_i-{\cal T}(Z))-a(2Z(1-a)-a)\xi_i\\
    &+a^2\left[\gamma{\cal T}(Z)+\theta E_c(Z)+H_c(Z)-I_i+a R_i\right],\\
 \gamma={}&\frac{(1-a)^2-e^{-2a}}{a^2}\in[-1,0],\qquad
 \theta=\frac{2a(1-a)-1+e^{-2a}}{a^2}\in[-4a/3,0],\\
 I_i={}&\frac2{a^2}\int_0^a e^{-2v}\int_{q+v}^Z Z_c(s)\,ds\,dv .
\end{aligned}
\]
\(\gamma,\theta\) の範囲は指数の二次上界、三次下界と \(1-a\le e^{-a}\) による。\(1-2v\le e^{-2v}\le1,\ 0\le-Z_c'(s)\le(1+E_c(z))/q\) より
\[
 (1-2a/3)Z_c(Z)\le I_i\le Z_c(Z)+2a(1+E_c(z))/(3q).
\]
従って角括弧は
\[
 \left[-4a E_c(Z)/3-2a(1+E_c(z))/(3q),\
           (1+\beta)E_c(Z)+2a Z_c(Z)/3\right]
\]
に入る。以下では \(a\le1/2\) を用いるので \(0\le2Z(1-a)-a\le2Z\) である。

\[
 L=\log(Q/z),\quad I_E=\int_z^Q E_c(v)\,dv=(z-1)H_c(z)+(1+Q)L-2Y,\quad
 F=(1-Q)/2+(1+Q)\beta/6+(1-e^{-Y-x})E_c(z).
\]
\(\xi\) の寄与は負で、絶対値は
\[
 2\sum_i a_i q_i \xi_i
 \ \le\ M=\alpha(1+\beta)
 \left[F\frac{Y^2}Q+
   \frac{1+Q}2\left(\frac{Y(z+Q)}2-z^2 L+\alpha\frac{Y^2}Q\right)\right].
\]
実際、(S2) の \(\Psi_i\) を開始点 \(z\) として使い、§4 から
\(2\Psi_i\le(1+\beta)(q^2-z^2)\) を得る。\(s\in[q,Z]\) では
\((q^2-z^2)/(qZ)\le1-z^2/s^2,\ Z\le s+\alpha\) なので \((1-z^2/s^2)(F+(1+Q)(s+\alpha)/2)\) を積分すればよい。

最後に \(E_c,Z_c\) の右端和を積分で抑え、\(\int_z^Q Z_c=E_c(z)\) と \(\sum a_i/q_{i-1}\le (1+\beta)L\) を使う。割引係数が \([0,1]\) にあるため、開始点での真の二次モーメントは
\[
 {\cal T}(z)+
 \left[-M-\alpha^2\left(4 I_E/3+2(1+E_c(z))(1+\beta)L/3\right),\
        \alpha((1+\beta) I_E+2\alpha E_c(z)/3)\right]                       \tag{S3}
\]
に入る。\(I_E\le Y E_c(z)\) も併用する。\(T_i\le\tau_i E_i,\ T_i^2\le E_i\nu_i(u^3),\ \nu_i(u^3)\le\tau_i T_i\) などとの交差は有効である。

ゼロ終端の \(1/Q\) 倍に対しては (S3) を使わない。\(h,E,T\) をこの測度の0,1,2次モーメントとすれば、常に第1枝を取った原子が \(v=1-\prod(1-a_i)\) に質量 \(1/Q\) を持つ（積は残る段のみ）。よって
\[
 T\ge v^2/Q+(E-v/Q)^2/(h-1/Q)
\]
を使える。残りの質量が0なら第2項は0とする。
