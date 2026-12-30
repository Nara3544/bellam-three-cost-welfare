# 最良の縮小率は段数でどう変わるか

[定理26](PROOF.md) の \(\rho_m\) は \(\rho_1=\rho_2=0\) から \(m=6\) まで狭義に増え、そこから先は狭義に減る。一方、\(m\rho_m\) は \(m=2\) 以降ずっと狭義に増える。特に
\[
 \begin{gathered}
 \rho_m-\rho_{m+1}>\frac{.01}{m(m+1)}\quad(m\ge6),\\
 (m+1)\rho_{m+1}-m\rho_m>\frac{.1}{m(m+1)}\quad(m\ge2),\\
 m\rho_m \ \longrightarrow\ L_\infty,\qquad
 1.90154710679569654869156431 < L_\infty <
 1.90154710679569654869156432 .
 \end{gathered}                                                            \tag{P13}
\]
従って \(\rho_m\le L_\infty/m\) の定数も最良である。

## 1　短い階段の比較

\(2\le m\le6\) の比較には [直接の包](../logs/contraction_check.txt) を使う。[spectrum.cpp](spectrum.cpp) は \(7\le m\le2499\) で [最小点の包含](../VALUES.md) を隣り合う二つの段数に適用する。[定理10の計算](../INTERLACE.md) と同じく試験点の座標と誤差半径を同じ実行から直接受け取る。各座標を半径分広げて (P2) の \(\rho_m\) の積を区間演算し、(P13) の二つの差を \(m(m+1)\) 倍して比較する。[記録](../logs/contraction_spectrum.txt) の最小下限はそれぞれ .1731 と 4.79 を超える。

## 2　端の二幅に沿った微分

以下は \(m\ge2500\)。[差分の包含](../differences/ERROR.md) と [定理10 (I5)](../INTERLACE.md) の連続な近似曲線を使う。変数 \(0<h\le1/2500\)、端点 \(r(h),Q(h)\)、段数密度 \(v(q,h)\)、対数積の密度 \(H(q,h)\) について [検査済みの不等式](../logs/differences.txt) は
\[
 \begin{gathered}
 .0665<r<.0695,\quad .568<Q-r<.575,\quad .144<r'<.146,\quad -.345<Q'<-.343,\\
 1.39<v<3.39,\quad .76<v_h<7.6,\quad -38<v_q<0,\quad
 .999<H<1.001,\quad .14<H_h<.36,\\
 \left|\int_r^Qv-1\right|<10^{-30}(2500h)^{12}.
 \end{gathered}
\]
プライムは全微分である。左端と右端からそれぞれ一段ずつ内側の位置 \(x,y\) を
\[
 \int_r^x v=\int_y^Q v=h,\qquad U=x-r,\qquad
 t=1-\exp\left(-\int_x^y H\right),\qquad
 F(h)=\frac{U}{h}\frac{t}{r+U}
\]
で定める。ここでは積分の全質量で割らない。\(h=1/m\) でのこの選択による位置のずれは左右とも \(h\,10^{-30}(2500h)^{12}/1.39\) 以下である。

両端の幅は \(.294h\) と \(.721h\) の間である。\(v\) は位置について減るので \(v(r)\ge(\int_r^Qv)/(Q-r)>1.737\)、従って \(v(x)>1.72\)。
\[
 \begin{split}
 v(x)U'&=1-\int_r^x v_h+(v(r)-v(x))r',\\
 v(y)y'&=v(Q)Q'-1+\int_y^Qv_h .
 \end{split}
\]
右辺の積分は各 \(7.6\cdot .721h\) 以下、\(v(r)-v(x)<38\cdot .721h\) なので
\[
 v(x)U'>.997,\quad .292<U'<.583,\qquad -1.57<y'<-.432 .
\]
\(t\) の指数中の積分の長さは \(.568-2\cdot .721h\) 以上、.575 以下。さらに
\[
 \frac{t'}t=\frac{1-t}t
       \left[H(y)y'-H(x)(r'+U')+\int_x^yH_h\right].
\]
従って \(.42<t<.44,\ -5<t'/t<0\)。

\(U/h\) の対数微分では \(1/h\) の相殺を先に行う。
\[
 \left(\log\frac Uh\right)'=
 -\frac{\int_0^1 [v_h(r+jU,h)+v_q(r+jU,h)(r'+jU')]\,dj}
          {\int_0^1v(r+jU,h)\,dj}.
\]
分母は \(v(x)>.997/U'\) 以上。よってこの対数微分は \(-7.6/1.72\) より大きく、上端は次の式の第1項で抑えられる。
\[
  -25<(\log F)'<
  \frac{\{38(.146+U'/2)-.76\}U'}{.997}
          -\frac{.144+U'}{.07}<-1 .
\]
左端には \(t'/t>-5,\ (r'+U')/(r+U)<(.146+.583)/.0665\) を使った。右端は \(U'\) の凸二次式なので .292 と .583 を代入すればよい。従って
\[
 F>.294\cdot .42/.07>1.75,\qquad F'<-1.75,\qquad (hF)'>1.7 .             \tag{P14}
\]

## 3　真の最悪の組への移行

\(h=1/m,\ s=2500/m,\ B_m=m(m+1)\)。[定理10 §4](../INTERLACE.md) の誤差は真の \(r,a_1,\ldots,a_m\) を通常のユークリッドノルムで比較したとき
\[
 \delta<2.6\cdot10^{-12}s^6,\qquad
 B_m\sqrt{m+1}\,\delta<.002,\qquad m B_m\delta<.04065 .
\]
同じ上界のうち第1式は、上の未規格化での \(r,U\) 一つずつについても位置のずれを足して使ってよい。実際 [勾配の証明](../differences/ERROR.md) で用いる
\(6\sqrt{1.2\cdot10^{-25}}+\sqrt{24\cdot8\cdot10^{-27}}<2.53\cdot10^{-12}\)
に余裕がある。

対数積については \(-\log(1-a)\) のリプシッツ定数 \(3/2\) とコーシー・シュワルツから、中間の幅だけの積を比較した誤差が \((3/2)\sqrt{m+1}\delta\) 以下。これに二つの位置のずれの \(1.001\) 倍と、各段の積分への置換誤差の和 \(10^{-29}s^{12}\) を加えても
\[
       |\tau_1-t|<.0031/B_m
\]
となる。指数が非正なので指数関数のリプシッツ定数1で積に戻せる。

\(a_1\) を \(u\) と書き \(ut/(r+u)\) の三変数の偏微分をとる。線分上で \(r>.066,\ t<.44,\ u<.722/m,\ u/(r+u)<.005\) である。最初の二変数 \(u,r\) に関する絶対値和は \(.44/.066<7\)、\(t\) に関する絶対値は \(11/m\) 未満。よって
\[
 |m\rho_m-F(h)|\le 7m\cdot 2.6\cdot10^{-12}s^6+11\cdot .0031/B_m
                         <.33/B_m .
\]
\(\rho_m,hF(h)\) の差はさらに \(m\) で割れる。(P14) を \(1/(m+1)\) から \(1/m\) まで積分し、両端の誤差を引けば (P13) の二つの狭義不等式を得る。

## 4　極限定数

\(h=0\) での値を下付き0で示す。\(H(q,0)=1\) と \(U/h\to1/v_0(r_0)\) より
\[
  L_\infty=\frac{1-e^{r_0-Q_0}}{r_0v_0(r_0)} .
\]
ここでは [近似解の係数 (F1)–(F5)](../differences/FORMAL.md) から \(v_0(r_0)\) をスカラーの端点データだけで計算する。以下零次の添字を省く。随伴の各成分は単項式への値であり、\(M(q)=\lambda_0(q)\)、\(\lambda_1(q)=1+Q-qM(q)\)。二次成分は \(\lambda_2'=2\lambda_2-2\lambda_1,\ \lambda_2(Q)=1\)。\(M'=M-(1+Q)/q\) により次の式は同じ微分方程式と右端条件を満たす。
\[
 \lambda_2(r)=2(1+Q)-2(1+r)M(r)+e^{2(r-Q)}
               +2(1+Q)e^{2r}\int_r^Q e^{-2z}\frac{dz}{z}.
\]
(F1) から \(B_2w(r)=dt(1-t)/r^2\)。零次の \(w=u+pt\) の方程式 \(u'=p,\ p'=K+u/q-p\) と \(u(r)=-d,\ p(r)=0\) から
\(2w^{[2]}(r)=(K-d/r)(1-t)+dt/r^2\)。従って (F4) の \(Z_0\) は
\[
 Z_0(r)=\frac{c+(K-d/r)(M(r)-\lambda_1(r))}{2}
             +\frac d{r^2}\left(\lambda_2(r)-\frac{\lambda_1(r)}2\right),
 \qquad v_0(r)=\sqrt{Z_0(r)/\nu_0}.
\]
ここで \(c=CM(r)\)。[整数区間計算](limit.py) は [端点の包](../logs/curves.txt) の定数項から [最終区間](../logs/contraction_limit.txt) を求める。積分には
\[
 \log(Q/r)+\sum_{n\ge1}\frac{(-2Q)^n-(-2r)^n}{n\,n!}
\]
を使う。指数関数もこの級数の各和も引数の絶対値は2以下で、80次で切った誤差は \(2^{82}/81!\) 以下。対数は \(\log(Q/(8r))+3\log2\) とし、各項の引数 \(x\in[1,2]\) を確認する。\(\log x=2\operatorname{atanh}((x-1)/(x+1))\) の正の級数で64項後の余りは \(3/3^{129}\) 以下。平方根は整数平方根で囲った。

## 再現

同梱の [近似解の係数と包含](../differences.sh) を使う。親フォルダで実行する。

    ./contraction.sh
    python3 -B mpverify.py --spectrum
    python3 -B contraction/limit.py logs/mp >logs/mp/contraction_limit.txt
    python3 -B contraction/check.py logs/mp >logs/mp/contraction_check.txt

[別処理系の隣接比較](../logs/mp/contraction_spectrum.txt) と [極限](../logs/mp/contraction_limit.txt) も参照。
