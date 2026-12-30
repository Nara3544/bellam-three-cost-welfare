# 端点と二次モーメントによる初期領域の証明

[一様な有界性](COMPACT.md) で得た箱から [定理13](PROOF.md) の (G1),(G3) へ進む。[aggregate.hpp](aggregate.hpp) はここに挙げる条件の共通部分だけを取る。空であれば元の箱を棄却できる。全ての \(m\ge2\) に適用する。

## 1　記号と分岐

\(u=a_1,\ v=a_m,\ t=\max a_i,\ Z=r+u,\ D=Q-v,\ Y=A-u,\ N=A-v,\ B=A-u-v,\ H=H_0,\ e=E_1\)。実装では \(A\) を M、\(H\) を h と書く。\(h\) に根の質量を加えるのは親フォルダの Chamber に移すときである。
[domain.cpp](domain.cpp) では \((r,A,t,u,v,H)\) を
\[
 [9\cdot10^{-7},1.5]\times[.0999,2]\times[0,.5]^3\times[0,300]
\]
で覆い、最大が先頭、末尾、途中の三つの場合に分ける。複数箇所で最大でもよい。途中のとき \(z=t\)、それ以外は \(z=0\)。従って \(u+v+z\le A\)。\(S_2=\sum a_i^2,\ x=\sum\chi(a_i),\ \chi(a)=-\log(1-a)-a\) に対し
\[
\begin{aligned}
 u^2+v^2+z^2\le S_2&\le u^2+v^2+\min\{z^2+(B-z)^2,tB\},\quad S_2\le At,\\
 \chi(u)+\chi(v)+\chi(z)&\le x,\qquad
 \tfrac12+\frac{S_2}{3A}+\frac{(S_2/A)^2}{4}\le\frac{x}{S_2}
                     \le\frac{\chi(t)}{t^2}.
\end{aligned}
\]
最後の下界は重み \(a_i/A\) による二次・三次モーメントの下界、上界は正係数級数による。\(t=0\) での商は \(1/2\) とする。従って \(0\le x<2\)。\(G\) に [BASE](../BASE.md) (B3) を使うほか、
\[
 G\le A+uY+Y^2/4,\qquad
 G\le A+(N^2-S_2+v^2)(1/4+v/(2D)).
\]
一つ目は先頭分 \(u(1+e)\) と残りの木に分け \(e\le Y\)。二つ目は最後の幅を外した接頭部で (B3) を使い、最後の根の枝は (B2) に \(b=0\) を適用する。

## 2　根の寄与と端の方程式

\(R_0=\sum a_i/q_{i-1}\) をこの文書だけの略記とする。
\[
 R_0\in u/r+v/D+\log(1+B/Z)+[0,1]Bt/(ZD),\qquad
 \log(1+A/r)+S_2/(2Q^2)\le R_0\le A/r .
\]
中央の段に対し左和と右和の差を \(t\int_Z^D q^{-2}\,dq\) で抑えた。各段の非根の分母は \(r\) 以上 \(Q\) 以下、かつ \(q_{i-1}\) 以上である。[SCALAR](../SCALAR.md) (5) より \(E_0\ge E_1\ge\dots\ge E_m=0\)。従って
\[
\begin{gathered}
 H-R_0\in[(G-A)/Q,(G-A)/r],\quad H\le(1+E_0)R_0,\quad E_0=A-rH,\\
 H_1=(Y-e)/Z\ge R_0-u/r,\qquad e\le Y(1-Z/Q),\quad
 A+ue\le G\le A+Ne.
\end{gathered}
\]
\(H\) の上限には [COMPACT](COMPACT.md) (C3) の正根も使う。

\(\sigma=[P/(1-u),1]\) とし、積分の各非根の \(1-x\) をこの区間で代用する。以下の \(\sigma\) の別々の出現箇所は異なる平均を表してよい。
\[
 H=H_1+u/r+\frac{u e}{r+u\sigma},\qquad
 Y-Z(H-u/r)=\left(1-\frac{Zu}{r+u\sigma}\right)e .                         \tag{A1}
\]
後者では係数が正のときだけ割り算する。\(\zeta=(r/(r+u\sigma))^2\) として [SCALAR](../SCALAR.md) (8) は
\[
 \frac{1+e}{Z}
   =\frac{C(1+H)}{K(1+r)(1-u)}+\frac b{r^2}(1+e\zeta).                      \tag{A2}
\]
これを \(b,e,K\) についても評価する。右辺第1項が正なので
\(u\le r^2(1+e)/(b(1+e\zeta))-r\)。また \(1+e\) で割るとき
\((1+e\zeta)/(1+e)=1-e(1-\zeta)/(1+e)\) を使う。依存性を減らすための式は
\[
 \tau=d/C=1-(1+A/(1+r))P,\quad
 \psi=b/G=1/(1/\tau+H),\quad \theta=H/(KG)=1/(d+C/H),\quad
 \frac{C(1+H)}K=G[1+(1+Q)\theta].
\]
\((1+H)/K<1000\) は \(H<300,\ K>1\) から従う。

## 3　二次モーメント

[COMPACT](COMPACT.md) (C1) の \(L,U,l_j,y_j,B_i\) を用いる。ここで \(B_i\) は接頭部の関数である。先頭段と最終段を分離すれば
\[
 U_0=\frac{u}{r^2}+\frac{u e}{(r+u\sigma)^2}+\frac{v}{D^2},\qquad
 \frac{B}{ZD}+\frac{G-A-ue}{Q^2}\le U-U_0\le \frac{H_1-v/D}{Z}.
\]
中央の根の項は \(1/q^2\) の左長方形和を使い、残る非根の重みは \(G-A-ue\)。また根の先頭と末尾を除いてコーシーの不等式を適用し
\[
 U\ge u/r^2+v/D^2+\frac{(H-u/r-v/D)^2}{G-u-v}
\]
を得る。最後の分母は区間上端と \(10^{-11}\) の大きい方で代用する。質量0なら分子も0である。さらに \(2B_i(y)\le(p_i+y)^2\) から
\[
 0\le bU-L\le\frac12\min\{(A/Q)^2(G-u(1+e)),\ G-2rH+r^2 U\}.              \tag{A3}
\]
最初の上界は先頭段で \(B_0=0\)、残りで \((p+y)/(r+p+y)\le A/Q\) による。二つ目は \(\sum_j\lambda_j(a_jx(1-r/l_j)^2)\) である。(A3) を \(G\) で割って \(\psi,\theta\) を入れた式も使う。\(H^2\le GU,\ U\le H/r,\ U\ge A/(rQ),\ U\ge u/r^2,\ U\ge v/D^2,\ H\ge v/D\) はいずれも前に挙げた式の帰結である。

## 4　最終段と最大段

最後の段の直前の (B1) で \(x=0\) とすると、\(\sum g_j=N-1+P/(1-v)\) である。下からは各 \(n_{j-1}\ge1-b/r\)、上からは (B2) を使い、[COMPACT](COMPACT.md) (C6) から
\[
 1-\frac bD+\frac{(N-1+P/(1-v))(1-b/r)}D
 \ \le\frac{G+(Q+v)H/K}{1-v}
 \ \le 1-\frac bD+\frac{N^2-S_2+v^2}{2D}.                                \tag{A4}
\]

最大が最後以外で \(t\) の区間下端が .19 以上のときだけ、次の補助条件を使う。最大幅の直前の和を \(p\)、\(Z_t=r+p+t\) とする。\(p=0\) または \(u\le p\le A-t-v\) である。
\[
 D_*=\max\{1,((1+t)p+b/Z_t)/Z_t\}.
\]
\(b\le(1+t)(r+t)^2\) なら \(D_*\le1+t\)。そのほかは定義式から上界を作る。(C5) で根の二次項を \(p/2\) 以下としたので、上界 \(\bar D\) に対し
\[
 \frac{G+(Q+t)H/K}{1-t}
 \le 1+\bar D(A-t)-p(\bar D-1/2)-b/(r+p).
\]

## 5　二分と順序の利用

各箱で上の包含を適用し、§§2–4 の後半を3回繰り返す。一部の入力では更新前の広い箱を引き続き使う。閉区間が離れれば棄却、狙う範囲に収まれば採用、いずれでもなければ二分する。根号や通常精度の比を使う分割点は元の区間の両端の内側であることだけが必要で、両方の閉区間を調べる。初期3場合の [検査](../logs/global_domain.txt) により (G1) が従う。

[順序](ORDER.md) が得られた後の実行は末尾最大だけでよい。\(m\ge n\) のとき [SCALAR](../SCALAR.md) (4) と (G2) より
\[
 u\le A/n,\quad v\le Q(1-e^{-\log(Q/r)/n}),\quad
 u\ge rv/D,\qquad S_2\le A(r+Q)\log(Q/r)/(2n).
\]
\(n=2\) として同じ初期箱で (G3) を得る。その後、有限範囲で \(n=m\) を指定する際には \(S_2\ge A^2/m\) も加え、入力の \(x,K\) と交差させる。この段階を含めいずれの検査でも、順序の仮定はその証明が終わった後にだけ使う。
