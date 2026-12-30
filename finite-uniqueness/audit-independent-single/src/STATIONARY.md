# 最小値を知らずに一つに決まる停留点

## 1　定理12

[主定理](PROOF.md) の全ての \(m\ge7\) に対し
\[
   z\in\Omega_m,\qquad \nabla\mathcal K(z)=0,\qquad
   \mathcal K(z)\le91/20
   \quad\Longrightarrow\quad z=z_m
\]
が成り立つ。\(z_m\) は階段族の最小点。対応する厚生比での閾値は \(91/111\)。主証明のうち階段族に関する定理1をこの証明で置き換えることもできる。以下では真の最小オッズを知らず、段数ごとの試験階段から与えられる上限に達していなくても、停留点の候補を検査できる。

まず [BASE.md](BASE.md) §§1–4 により最小点が存在し、7段の試験例と分割から最小オッズは \(91/20\) 未満。従って対象集合は空でない。二つの停留点を \(z,z'\) とし、\(K=\mathcal K(z)\ge\mathcal K(z')\) とおく。固定したこの \(K\) で
\[
  \Phi_K(z)=0,\qquad\nabla\Phi_K(z)=0,\qquad
  \Phi_K(z')=\frac{G(z')}{1+Q(z')}(\mathcal K(z')-K)\le0 .
\]
二点を結ぶ線分の上で \(\nabla^2\Phi_K\) が正定値なら、互いに異なる点で最後の不等式は成立しない。**値の等しさを先に仮定していない**。以下の目的は、二点それぞれのオッズを含む区間を計算し、そこでの任意の \(K\) に対して全線分上でこの正性を保証することである。

## 2　共通の初期領域

\(K\) をその点自身のオッズに戻す。[BASE.md](BASE.md) §3 は全ての内点停留解で \(d<Kr\) を与える。\(.002<r<12,\ .15<A<1.75\) は同 §5 の冒頭通りである。以下は幅に順序を課す前に使える補強である。

**連続比較の拡張。** \(A\le1,\ Q\le4/3\) なら、全ての幅列で
\[
 H_i\ge H_c(q_i),\quad E_i\le E_c(q_i),\quad G\le G_c .
\]
実際、[SCALAR.md](SCALAR.md) (6) の誤差 \(e_i\) に対し、\(a=a_i,\ q=q_{i-1},\ Z=q_i\) とする。 \(\omega\ge1/2+a/(6Z)\)、\(w(a)\ge a^2(1/2-a/6)\)、\(f(q+v)-H_c(Z)\ge1/Z\) を同時に使う。非根の非負項を捨てても
\[
 \frac{qZ}{a^2}e_i\ \ge\
 \frac{1-(Q-q)}2 +\frac{a}{6}\left(\frac{1+Q}{Z}-q\right)>0 .                \tag{S1}
\]
\(Q-q\le A\le1,\ (1+Q)/Z\ge1+1/Q>Q\)。従って後ろから \(\xi_i=H_i-H_c(q_i)\ge0\)。\(G=\sum a_i(1+E_i)\) と \(E_c\) の非増加から残りも出る。

[station_domain.cpp](station_domain.cpp) では \(A,r\) を二分して二種類の箱を除く。まず [BASE.md](BASE.md) (B4) の長方形の外。次に大きい幅 \(a_i\ge c\) を持つ可能性で、\(c\) は二進の .3199。このとき \(x\ge\chi(c)\) とする。両方で \(d\le Kr\) と
\[
 C+d(L+J/Q)-K(A+J)\le0,\qquad J=\frac12\int_0^A \frac{p^2}{r+p}\,dp
\]
を使う。後者は (B3) と \(d/Q<K\) による。さらに \(A\le1,\ Q<1.33\) を確認できる箱で (S1) から
\(1+Q+d(1+H_c(r))-K G_c\le0\) を使う。\(C,d\) は \(x\) の下限を、\(K\) は共通の上限を用いる。[計21,114節点](logs/station_domain.txt) で、全ての停留点が (B4) の領域に入ると分かる。ただし今回は最終不等式の上端 \(K=4.55\) を許す。

[BASE.md](BASE.md) §6、[ORDER.md](ORDER.md)、[RATIO.md](RATIO.md) は \(K\le4.55\) でそのまま有効。したがって二種類の順序を得る。ここまでに段数に応じたオッズの上限は必要ない。

## 3　有限側

[station_base.hpp](station_base.hpp) は [traverse.hpp](traverse.hpp) と [cover.hpp](cover.hpp) を読み込む箇所でだけ出発箱の関数を差し替える。差し替え後は \(K\in[.5,91/20]\) の全域を覆う。このほかは [FINITE.md](FINITE.md) の手順を変えずに [185件](logs/station_finite.txt) を再計算した。各箱で使う目的値等式と停留式はその箱内での \(K\) についてのもの。最終的な行列を評価する際、全ての生存箱の \(K\) の包を用いる。行列の最大残差は \(3.97\cdot10^{-12}\) 未満である。

## 4　任意の大きな段数での候補の追加評価

\(m\ge N=192\)。段数による上限を使わないまま [TAIL.md](TAIL.md) §1 の最初の被覆を行う。外側の分割パラメータは512。ここで一旦併合した箱の \(r,A\) の各辺を32等分し、既に得た四本の帯と交差する。各小箱で [SCALAR.md](SCALAR.md) と次の端点収縮を5回繰り返す。実装は [station_end.hpp](station_end.hpp)。\(u,v\) は各回に総和と順序だけから囲い直す。

\(u=a_1,\ v=a_m,\ \beta=u/r,\ S_2\le A\bar a,\ \tau=1-\exp(-A-x)\) とする。ここで \(\bar a\) は [SCALAR.md](SCALAR.md) §3 の全体に対する重み付き平均の上限。以下の追加収縮には \(Q\le1,\ v(1+\beta)\le2\) を確認した箱だけを使う。\(H_c=H_c(r),\ E_c=E_c(r),\ Z_c=H_c-E_c\) とおき、
\[
 F=\frac{1-Q}2+\frac{1+Q}6\beta+\tau E_c .
\]
(S1) と [SCALAR.md](SCALAR.md) (7) より
\[
 0\le e_j\le\frac{a_j^2}{q_{j-1}q_j}
              \left(F+\tfrac12(1+Q)q_j\right),\quad
 0\le\xi_i\le\sum_{j>i}e_j .
\]
同節の評価から \(0\le \xi_0\le F\bar a A/(rQ)+(1+\beta)(1+Q)\bar a L/2\)。
ここで次の利得差の上界を使う。
\[
 0\le G_c-G\le
 \frac{1+\beta}{2}\left(F+\frac{(1+Q)Q}{2}\right)S_2+
 \frac{\bar a}{2}(E_c+v Z_c).                                               \tag{S2}
\]
実際、[FINITE.md](FINITE.md) §2 での分解の第1項は
\[
 \sum_i a_i q_i\xi_i\le\sum_j e_j\sum_{i<j}a_iq_i,\qquad
 \sum_{i<j}a_iq_i\le(1+\beta)(q_{j-1}^2-r^2)/2 .
\]
最後は各 \(q_i\le(1+\beta)q_{i-1}\) と左長方形和を使った。分解の第2項は \(Z_c(s)=H_c(s)-E_c(s)\) の単調性から \(\frac12\sum_i a_i^2 Z_c(q_{i-1})\) 以下。\(a_i\) を重みとする逆順のチェビシェフ不等式で二乗の一因子は \(\bar a\) にできる。残りの左長方形和は、積分 \(E_c(r)\) と \(v\) に全変動 \(Z_c(r)\) を掛けたものの和以下である。

最後の幅の直前を \(q=Q-v\)、[SCALAR.md](SCALAR.md) §4 の全曲率上限を \(D_*\) とする。[FINITE.md](FINITE.md) (3) で \(0\le F_{\rm local}\le K\) なので
\[
 e^R_{m-1}\in[-D_*(q^2-r^2)/2,KS_2],\qquad
 e^L_{m-1}\in e^R_{m-1}/q-[0,D_*]/2 .
\]
\(F_{\rm local}\) は同式の \(F\) であり、\(d<Kr\) を使った。さらに \(\delta=u/(r+u)\) として
\[
 0\le w_2\le\delta^2\tau E_c/(1-\delta\tau),\quad
 0\le w_3\le E_c((1-\delta\tau)^{-2}-1).
\]
これは \(t\le\tau,\ E_1\le E_c\) から従う。これで [FINITE.md](FINITE.md) (4) の誤差引数が全て数え上げ抜きで得られ、同じ区間ヤコビ行列で収縮できる。

## 5　線分の検査と再実行

全小箱の一次量 \(r,A,A-jr\) と \(K\) の包を取り、[幅の評価](WIDTH.md) と [一括証明](TAIL.md) §§2–6 を適用する。収縮後の包は
\[
 .06259<r<.07499,\quad .55777<A<.58323,\quad 4.0314<K<4.0823 .
\]
[再計算](logs/station_uniform.txt) は正定値の検査を15個の小箱で終え、最終シュール補の下限は .02738 を超えた。この段階では端点の等式を一切使わない。従って §1 の議論により定理12が従う。

    ./run.sh
    ./station.sh

[検査概要](logs/station_check.txt) は [verify_station.py](verify_station.py) で作り直せる。主定理の一意性は本節の追加収縮なしにも検証される。
