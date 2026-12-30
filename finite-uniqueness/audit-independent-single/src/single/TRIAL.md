# 一つの三次曲線から全段数の比較例を作る

## 1　主張

\(m\ge7,\ p=1/m\) とする。階段の記号、行の再帰は [RATIO](../RATIO.md) §§1–2 に従う。\(K_m\) を階段族でのオッズの最小値、\(K_{\rm all}\) を費用高々 \(m+1\) 点の一般の組での最小オッズとすると
\[
 K_{\rm all}\le K_m < \kappa(p):=\frac{101+89p}{25}.                                \tag{1}
\]
最初の不等式は [TRANSFER](../TRANSFER.md) (T4) だけを使う。一般の組についての等号分類はまだ用いない。

次の正規化した三次曲線の等間隔標本をとる。
\[
 \begin{aligned}
 r&=(68+151p)/1000,\qquad A=(573-453p)/1000,\quad Q=r+A,\\
 q(t)&=r+A(17t+22t^2-7t^3)/32,\qquad
 q_i=q(ip),\quad a_i=q_i-q_{i-1}.
 \end{aligned}                                                                  \tag{2}
\]
\(q'(t)>0\) は \(0\le t\le1\) での二次式の両端から明らかである。
時刻 \(0\le t\le1-p\) において、以下では \(q=q(t)\) と略す。
\[
 Z=q(t+p),\quad Y=Q-Z,\quad
 w=A[17+22(2t+p)-7(3t(t+p)+p^2)]/32,\qquad
 a=pw=Z-q,\quad z=Z-aY.
\]
段 \(i\) に対応するのは \(t=(i-1)p\) である。\(K=\kappa(p)\) を固定し
\[
 P=\prod_i(1-a_i),\quad C=(1+r)/P,\quad d=C-1-Q,\quad
 T_K=C+dH-KG
\]
とする。\(G>0\) だから (1) の狭義不等式はこの曲線で \(T_K<0\) を示せば足りる。

## 2　多項式で帰納法を検査する

\(y=7p\) とおく。使う五つの多項式 \(B,V,D,U,S\) は \(t\) について18次以下、\(y\) について6次以下である。[整数係数](certificate.json) の順に P,V,D,U,S の行列の成分 \((i,j)\) が \(10^{12}[t^iy^j]\) を与える。P の文字はここでは \(B\) を指す。\(F(0),F(1)\) の引数は時刻とし、\(y\) は変えない。
\[
 \delta F=\frac{F(t+p,y)-F(t,y)}p
\]
は多項式として \(p=0\) にも定義する。\(E=2\cdot10^{-8}\)。検査する等式は
\(B(0)=1,\ D(0)=S(0)=0\)。次の15多項式が \(0\le p\le1/7,\ 0\le t\le1-p\) で全て正になることを §4 で検証する。右の分類は [検証ログ](../logs/single_trial.txt) に対応する。
\[
\begin{array}{ll}
 E,\quad w,\quad 1-a,\quad z &\text{eps, positive-step, step-below-one, denominator}\\
 E+\delta B+wB,\quad E-\delta B-wB,\quad B(1)-E &\text{P-low, P-high, positive-P}\\
 1+r-(1+Q+U(0))(B(1)+E)&\text{C-low}\\
 (1+Q+V(0))(B(1)-E)-(1+r)&\text{C-high}\\
 \delta V+wV-wZK&\text{V}\\
 z^3(\delta D+w(2-a)D)-w a^2Yz^2D-2waZV&\text{D}\\
 wZK-wU-(1-a)w(q+a/2)D-\delta U&\text{U}\\
 U-a(q+a/2)D&\text{R}\\
 wY(U-aqD/2)-qZ\delta S&\text{S}\\
 r(AK+S(1)-(1+Q+V(0)))-AV(0)&\text{final}.
\end{array}                                                                      \tag{3}
\]

まず \(B(t+p)=(1-a)B(t)+e,\ |e|\le pE\) である。各段で \(0<1-a<1\) だから、反復して \(|P-B(1)|\le mpE=E\)。従って
\[
               U(0)<d<V(0).
\]
ここで下側は \(C\ge(1+r)/(B(1)+E)\)、上側は \(C\le(1+r)/(B(1)-E)\) を使った。

各段に入る直前の行を \(W\) とし、行の引数は \(v\) と書く。時刻の多項式 \(D\) と区別して
\[
 \mathscr D(v)=-W''(v),\qquad R(v)=(q+v)W'(v)-W(v),\qquad M(v)=K+W(v)/(q+v).
\]
次の包含を保つ。
\[
 U(t)\le R(0)\le V(t),\qquad
             0\le\mathscr D(v)\le D(t)\quad (0\le v\le Q-q).                       \tag{4}
\]
初期行は \(W=-d\) であり、包含は成り立つ。\(R'=-(q+v)\mathscr D\) から
\[
 0<U-a(q+a/2)D\le R(v)\le V \qquad(0\le v\le a).
\]
次段の \(R^+(0)=(1-a)R(a)+aZK\) には (3) の U と V の行を \(p\) 倍すれば上下界が出る。また \(0\le v\le Y\) において
\[
 \mathscr D^+(v)=(1-a)^2\mathscr D(v+a(1-v))+
 \frac{a^3v}{q+a(1-v)}\mathscr D(a(1-v))+
 \frac{2a^2Z}{(q+a(1-v))^3} R(a(1-v)).
\]
\(0\le Y\le A<1\) なので二つの引数は前段の範囲に入り、最後の \(R\) の引数は \(a\) 以下。各分母の底は \(z\) 以上だから、全体は0以上で
\[
 \mathscr D^+(v)\le ((1-a)^2+a^3Y/z)D+2a^2ZV/z^3 < D(t+p).
\]
最後の不等式は (3) の D の行に \(p/z^3\) を掛けたもの。これで (4) が帰納的に成り立つ。この推論に最小点の条件は一切ない。

## 3　最終行の符号

\(\Delta M_i=M_i(0)-M_{i-1}(0)\)。\(W^+(0)=W(a)\) により
\[
 \Delta M_i=\frac{a}{Z}\left(\frac{R(0)}q-a\int_0^1(1-v)\mathscr D(av)\,dv\right)
       \ \ge\ \frac aZ(U/q-aD/2).
\]
(3) の S の行を用いると \(Y\Delta M_i\ge S(t+p)-S(t)\)。一方、\(W^+(1)=W(1)+aM(0)\) であるから
\[
 \begin{aligned}
 T_K&=1+Q-W_m(1)=C-\sum_i a_i M_{i-1}(0)\\
 &= C-A(K-d/r)-\sum_i(Q-q_i)\Delta M_i\\
 &\le 1+Q+V(0)-AK+AV(0)/r-S(1)<0 .
 \end{aligned}
\]
最後は (3) の final の行である。これで (1) が従う。例えば \(m\ge7,9,12\) の三範囲では順に \(K_{\rm all}<4.55,4.44,4.36\) となる。

## 4　独立に書いた二通りの整数検証

[提案プログラム](propose.py) は差分方程式に小さな余裕を加え、時刻について選点法で解き、\(y\) の7点で補間し、係数を丸めている。採否は (3) のみで決まる。この近似の誤差や解法の成否を分布の性質として仮定しない。保存した係数の検査は Python 3.9 以上の標準ライブラリだけで行える。以下は astra29-bellam の直下から実行する。

~~~sh
python3 -B single/verify.py single/certificate.json
python3 -B single/interpolate.py single/certificate.json
~~~

**冪係数からの変換。** [verify.py](verify.py) では \(t=x(1-y/7)\) により単位正方形に移し、多項式を正整数分母と整数係数の組で演算する。二変数で次数が \(n,l\)、冪係数が \(a_{ij}\) のとき、ベルンシュタイン係数は
\[
 b_{uv}=\sum_{i\le u,\,j\le v}
       \frac{\binom ui\binom vj}{\binom ni\binom lj}a_{ij}.
\]
これは二項展開から従い、\(n!l!\) 倍して整数で計算する。基底は非負で和が1だから、全係数が正なら端点を含めて正となる。必要に応じ、隣接係数の中点を取るド・カステリョー法で区間を二分する。S の行で \(x\) を一度、final の行で \(y\) を一度二分すれば足り、他の13行は無分割。ログ末尾の数値は下界を \(10^{15}\) 倍して切り下げたものである。

**節点からの補間。** [interpolate.py](interpolate.py) では式を別に書き、正方形の節点 \((i/35,j/51)\) で全てを有理数で計算する。\(p=0\) では導関数を用いる。次数の上限が \((35,51)\) になることも直接分かる。実際、\(q,Z,Y\) の次数は各々高々 \((3,4)\)、\(w,a,z\) はそれぞれ \((2,3),(2,4),(5,8)\)、各多項式の値の次数は \((18,24)\) 以下、差商は \((17,23)\) 以下。D の行では
\[
 (2-a)z-a^2Y=(2-a)Z-2aY
\]
とまとめると \(z^3\delta D+wz^2[(2-a)Z-2aY]D-2waZV\) となり、前述の次数に収まる。従ってこの節点での値は多項式を一意に定める。時刻0の三等式も次数6以下の式を52点で検査するので十分である。

一変数の \(n+1\) 節点 \(j/n\) から、両半区間について \(x=(b+u/(1+u))/2,\ b=0,1\) で斉次化する。ラグランジュ基底の共通分母 \(2^n n!(1+u)^n\) を払った分子は
\[
 (-1)^{n-j}\binom nj\prod_{0\le k\le n,\ k\ne j}
       [(bn-2k)+(bn+n-2k)u].
\]
両変数に適用して、全 \(15\cdot4\cdot36\cdot52=112320\) 個の係数が狭義正であることを [確認](../logs/single_interpolate.txt) した。定数項と最高次も含めたので閉区間全体を覆う。どちらの検証も浮動小数点による正負判定を行わない。
