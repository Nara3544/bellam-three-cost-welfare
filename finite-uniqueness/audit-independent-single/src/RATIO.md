# 補題 R　幅は増え、相対幅は減る

費用の支持点数を \(k\) としたときの段数を \(m=k-1\) とする。以下の式で \(a_i\) はハザード、\(q_0=r, q_i=r+\sum_{j\le i}a_j, A=q_m-r, Q=q_m\)。\(P=\prod_i(1-a_i), C=(1+r)/P, d=C-1-Q\)。比較オッズを \(K\) と書く。

**主張。** 次の前提のもとで、任意の内点停留解について
\[
  \frac{a_1}{q_0}>\cdots>\frac{a_m}{q_{m-1}} .
\]
具体的に使う仮定は以下の通り。
* \(0<a_1\le\cdots\le a_m\le.32,\ .015\le r\le.33,\ .33\le A\le .97,\ -\log P\le1.1,\ 0<d\le Kr,\ 0<K\le4.55\)。
* 後述の各行で、次のハザードの長さまで \(M'\ge0\)。
* \(C+dH-KG\) の隣接幅の差方向で停留する。\(G,H\) は閾値木の総利得と根以外の総重量。

すべての \(k\ge8\) の最小点がこれらを満たすことは [前提と初期領域](BASE.md) と [幅の順序](ORDER.md) で示す。§§1–3 の恒等式には二幅の大小関係は不要で、§2 の曲率上界には二幅より前の幅がすべて \(u\) 以下であれば十分である。\(P^{-1}\le1+(A+Kr)/(1+r)<3<e^{1.1}\)。

**帰結。** \(L=\log(Q/r)\) とすると
\[
q_j\ge r e^{jL/m},\quad a_1\ge r(e^{L/m}-1)\ge rL/m,\quad
 a_m\le Q(1-e^{-L/m})\le QL/m.
\]
これは \(\log(q_i/q_{i-1})\) が減少することから直ちに従う。特に先頭の対数幅は \(-\log(1-a_1)>0.046/m\) である。\(r\log(1+A/r)\) は両変数について増加し、\(.015\log(23)>.046\)。両端の係数は半径と総和が絞れるたびに強くなる。

## 1　関数による表現

最初は \(W=-d, q=r\)。一段の更新を
\[
 M(t)=K+W(t)/(q+t),\quad s=1-t,\qquad
 W^+(t)=W(t+as)+at M(as),\qquad q^+=q+a
\]
とする。LAST-SPLIT (2),(5) の非正規化した行であり、\(C+dH-KG=1+Q-W_m(1)\)。具体的には \(W_i(t)=-d+\sum_{j\le i}(a_j-z_j)M_{j-1}(z_j)\) で \(z_j=a_j(1-t)P_i/P_j\)、\(P_i=\prod_{j\le i}(1-a_j)\)。これを最後の項とそれ以外に分ければ上式になる。

更新の同次部（式の \(K\) を0としたもの）を \(\mathcal L\) と書く。段 \(i\) の直後から残りの同次部を適用して最後に1で評価する正の線形汎関数を \(\lambda_i\) とする。これは正測度である。\(h_0=\lambda_0(1)=1+H\)。各 \(\mathcal L\) は1を1以上に写し、\(q+t\) を \(q+a+t\) に写す。ゆえに
\[
 \lambda_i(1)\le h_0,\quad \lambda_i=\delta_1+\nu_i,\quad
 \int(q_i+t)\,d\nu_i=Q-q_i.
\]
残りの段を逆からたどると、最初に第2項を取るまで \(t=1\)、その時 \(t=0\) となり、以後の各段で \(1-t\) は少なくとも \(1-a\) 倍される。従って \(\nu_i\) 上では \(0\le t\le1-P/P_i\le\min(Q-q_i,.67)\)。

## 2　曲率の上界

\(R=(q+t)W'-W,\ D=-W''\) と書く。\(R'=-(q+t)D,\ M'=R/(q+t)^2\)。更新の微分から
\[
 R^+(0)=(1-a)R(a)+a(q+a)K,
\quad
 D^+(t)=(1-a)^2D(t+as)+a^2\left[\frac{2(q+a)R(as)}{(q+as)^3}+\frac{at D(as)}{q+as}\right].
\]
物理区間上の \(R\ge0\) から全 \([0,1]\) 上で \(D\ge0\)。従って \(R(t)\le R(0)\le Kq\) である。最後の不等式は初期条件と \((1-a)q+a(q+a)\le q+a\) から帰納法で従う。

ここから隣接する二幅 \(u,v\) の直前を基準とし、そのときの \(q,W\) を用いる。\(p=q-r\)。\(0\le y\le u+v-uv\) で
\[
 0\le D(y)/(2K)\le e:=f(\sigma)u\log(q/r),\quad
 f(b)=\begin{cases}1&b\ge2/3,\\4/(27b^2(1-b))&b<2/3.\end{cases}
\]
ここで \(\sigma\) は二幅までの累積生存率の下限で、\( e^{-1.101}\) と
\((1-u)(1-v)\exp[-p(1+u/(2(1-u)))]\) の大きい方を使える。実際、前の幅 \(b\le u\) には \(-\log(1-b)\le b+b^2/(2(1-b))\)。更新を逆にたどっても全引数で \(s\ge\sigma\) が保たれる。二つの \(D\) の係数和は \((1-a)^2+a^2(1-s)/s\le1\) （\(a\le2s\)）。源を \(2K\) で割った量は、その段の直前の座標を \(z\) とすると
\[
 \le \frac{a^2}{z+a}\frac{(1+a/z)^2}{(1+s a/z)^3}\le \frac{ua}{z+a} f(\sigma).
\]
最後は非負の引数についての一変数の最大値。右端長方形和が対数以下なので主張を得る。

## 3　隣接停留式

\(Z=q+u,\ E=q+u+v,\ \Delta=v-u\) とおく。\(\lambda=\lambda_{i+1}\) はこの二幅の**直後**の汎関数とする（\(u=a_i\)）。各引数 \(t\) で
\[
\begin{aligned}
 x&=u(1-v)s,&y&=u(1-vs),&z&=y+vs,&T&=t+(u+v-uv)s,\\
 l&=z-x=ut+vs,&B&=u(t+vs),& w&=q+z,& V&=Z+vs,\\
 X&=M'(x),&Y&=M'(y),&N&=M'(z),&J&=K+M(y)-M(z).
\end{aligned}
\]
\(L=M[x,z]\) （ここだけ割差）、\(C_x=(X-L)/l,\ C_z=(L-N)/l\) と定める。\(d\) を固定した二段の出力は厳密に
\[
 W(T)+ B M(x)+vt (M(z)+uvs J/V)
\]
である。\(\partial_u-\partial_v\) で微分すると \(\Delta g-uv f\) となる。ただし
\[
\begin{aligned}
 f={}& t^2 C_z-s(t+vs) C_x-s^2 L
 +\frac{ts}V[(1+vt/V)J-v(Y-tN)],\\
 g={}&t(t-s)L+s\left[M(x)-W'(T)-B X-vt N
 +\frac{vt}V(J-uvs(Y-N))-t(B C_x+vt C_z)\right].
\end{aligned}
\]
例えば \((\partial_u-\partial_v)(x,y,z)=(s(1-\Delta),1-\Delta s,t-\Delta s)\) で、整理に \(X=L+l C_x, N=L-l C_z\) を使う。\(d\) の微分は \(-C\Delta/((1-u)(1-v))\)。従って停留式は
\[
 \Delta\left[\frac{C h_0}{(1-u)(1-v)}+\lambda(g)\right]=uv\lambda(f).\tag{R}
\]

## 4　除外する場合と区間評価

相対幅が下がらなければ \(v\ge u+u^2/q\)。従って \(\Delta>0\) かつ \(u\le uv/\Delta\le Z\) である。\(b=u,Z\) それぞれについて
\[
 C_* h_0+\lambda((g-bf)/K)>0,\qquad C_* =\frac C{K(1-u)(1-v)}
\]
を示せば、一次性により (R) と矛盾する。以下では \(M,W,R,D,L,X,Y,N,J,C_x,C_z,f,g\) をすべて \(K\) で割ったものに読み替える。\(\rho=R(0)/q\in[0,1]\)。

\(e_x=-W[x,x,z], e_z=-W[x,z,z]\) とおくと \(0\le e_x,e_z\le e\)。割差の積の公式から
\[
 (q+x)C_x=L+e_x,\quad w C_z=L+e_z,\quad
 w L=R(x)/(q+x)-l e_x .
\]
よって \(-le/w\le L\le\rho q/((q+x)w)\)。また \(T\ge z\) なので
\(M(x)-W'(T)\ge 1-w L+l e_z\)。
根 \(t=1\) では \(g-bf=(1-b/Z)L-(b/Z)e_z\) である。その下限は
\[
 r_Z=-e,\qquad r_u=\rho q/Z^2-e(u/Z)(1+q/Z).
\]

残りの引数では、\(x,y\le u\) から \(Y\ge0, Y\ge N\)、\(N\ge-2evs/w\)。\(0\le J\le1+(vs)^2e/w\) は \(y,z\) 間の同じ割差公式と \(R(y)\le q\) から従う。
\[
 B_b=(v-b(1+vt/V))J+v(b-uvs)(Y-N)+bv s N
\]
の後二項の和は \(-v(uvs-bt)^+ 2e vs/w\) 以上（\(N\ge0\) と \(N<0\) で分ける）。\(b=Z\) のとき \(J\) の係数を \(vsE/V-Z\) と書く。

上記の \(W'(T)\) の評価だけを使い、\(X,N\) を消去すると下限は次になる。
\[
\begin{aligned}
 g-bf\ \ge{}& s+[t(t-s)-s(E+ut)+bs^2]L+s l e_z\\
 &+s(t+vs)(b-u(l+t))C_x+[s vt(l-t)-bt^2] C_z+st B_b/V .
\end{aligned}
\]
\(C_x,C_z\) を消去し、\(b=Z\) での下限の \(L\) の係数と定数部を
\[
\begin{aligned}
 d_Z&=-st(q+2u+v+u^2(t+vs)/(q+x))+(vs)^2t/w,\\
 n_Z&=s+s(t+vs)(1-u^2t/(q+x))e_x+(sl-t^2+(vs)^2t/w)e_z+st B_Z/V
\end{aligned}
\]
とする。\(u^2\le q(v-u)\) から \(e_x\) の係数は非負。\(b=u\) なら
\[
 d_u=d_Z+q(t^2/w-s(t+vs)/(q+x)-s^2).
\]
\(n_u\) は \(n_Z\) で \(1-u^2t/(q+x)\) を \((x-u^2t)/(q+x)\) に替え、\(e_z\) の係数に \(qt^2/w\) を加え、\(B_Z\) を \(B_u\) に替える。

\(S=Q-E\) とする。\(h_0\ge\lambda(1)\) で、\(\int(E+t)d\nu=S\)。従って \(C_*+r_b>0\) と
\[
 (E+t)(C_*+r_b)+ S(C_*+n_b+d_b L)>0
\]
で十分（\(S>0\) なら \(d\nu/S\) で積分する）。\(S=0\) は根だけでよい。
\(\rho\) は0と1の両方を検査すれば十分。\(r_b\) は一次で、\(L\) の許容区間も両端が一次だからである。

## 5　再現

`ratio.cpp` と `interval.hpp`。四変数 \((q,u,v,t)\) について、\(q\in[.0149,1.33]\)、\(0\le u,v\le.321\)、\(0\le t\le.67\) を閉区間の二分で覆う。\(S\ge t\)、\(A\ge p+u+v+t\)、\(A^2\le 2Kr\)、\(p=q-r\) を使う。\(C_*\) の下限には \(C\ge(1+q)e^t/((1-u)(1-v))\) と \(C\ge e^{.325}\) を使う。根だけのときは \(t=0\) としてよい。\(C_*+r_u\ge C_*-e\) も用いた。区間演算の説明は本体参照。

```
./compile.sh ratio.cpp -o scratch/ratio
scratch/ratio
```

[記号検算](symbolic.py) は二段の元の再帰に \(W(z)=(q+z)(M(z)-K)\) を代入して微分し、(R) で使う二項への分解と比較する。さらに \(\tau=W'(z)-W'(T)\) を文字として、§4 の最初の下界に \(s\tau\) を戻した等式、二つの \(b\) での \(d_b,n_b\)、根の分離と割差の恒等式を [整数係数の式として照合](logs/symbolic.txt) する。
