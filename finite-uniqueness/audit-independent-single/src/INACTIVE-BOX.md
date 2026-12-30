# 補題 I の閉区間被覆

[ACTIVATION.md](ACTIVATION.md) の式番号を使う。[activation.cpp](activation.cpp) の正しさをここで示す。計算は [区間の規約](ARITHMETIC.md) に従う。オッズの真値は \(K\)、コードの K は検証済みの二進の上限 \(\kappa\) である。

## 1　範囲と上限

[ログ](logs/active.txt) の BAND 行ごとに、開始の \(k\) で段数 \(m=k-1\) の試験階段を取り、オッズ \(h/1000\) を試す。\(m\le9\) なら全枝、他は [BASE.md](BASE.md) §5 の再帰の包含により、いずれも \(T_{h/1000}<0\) を確認する。[witness.hpp](witness.hpp) を参照。従って (T4) により開始点で \(K<h/1000\)。高々 \(k\) 点の問題だから、同じ上限が帯の全ての \(k\) に使える。コードでは \(h/1000\) の区間上端を使う。

帯の終端を \(k_*\) とする。有限の場合の \(N_*\) は、\(j=1\) なら \(k_*-2\)、\(j\ge2\) なら \(k_*-3\)。最後の \(k\ge59\) の帯では両方とも \(\infty\) とし、ログの右端と N を0で表す。最低の有限 \(N_*\) は5。各帯の次の開始点は前の終端に1を足した値とする。

\(A<1\) と (3) より \(e^A(1+R+M)\le(1+\kappa)A(1-u)\)。\(e^A/A\ge e>2.718\)、かつ \(0<A\le .22\) なら \(e^A/A>5.55\)。従って
\(A>.22,\ u<.52,\ R+M<1.05\)。
また \(R\ge b>d\ge(e^A-1-A)/4.55>.004\)。そこで初期箱は
\[
 (A,u,R,M)\in[.22,1]\times[0,.52]\times[.004,1.05]\times[0,1.05].
\]
ここでは \(M>0\) を使って各条件を正規化してからこの閉箱に拡張する。0そのものを正として除算しない。

## 2　各箱での評価

下線と上線は箱の下端と上端、またはそこでの外向きの囲いとする。\(a=A(1-u)\) は直接囲う。次の式で真値を抑える。
\[
 \begin{aligned}
 \underline C&= C_0(\underline A),\\
 \underline\delta&=(\underline C-1)(1+\underline R)-\underline A+\underline A\,\underline u,\qquad
 d_-=(\underline\delta+\underline C\,\underline M)/\kappa,\\
 z_+&=\left.\frac a{W_0}\right|_{(\overline A,\overline R,\overline u)},\qquad
 b_+=\min(\overline R,z_+).
 \end{aligned}
\]
実際 \(C_0'(A)\ge1\) であり、\(\underline\delta\) の式は \(A\) を増すと増える。また
\[
 \frac{W_0}{a}=\int_0^1(R+u)^{-1/N_*}
       (R+u+A(1-u)t)^{1/N_*-1}\,dt
\]
は各変数について非増加である。従って \(d_-< b\le z\le z_+\) である。(3) が不可能な箱、\(d_-\ge b_+\) の箱は除く。

\(C/A\) の下界 \(P\) には、\(\overline A<.8\) なら \(C_0(\overline A)/\overline A\)、他は \(2.71\) を使う。\(C_0(A)/A\) は \(A\le N_* /(1+N_*)\) では非増加である。(6) の \(U/A\) の上限は
\[
 U_+=1+\beta\left[
  \frac{I(\overline A,\underline R)}{\overline A}
  -\frac{3(\underline A-\overline R)_+^2}{16 N_*\overline A}\right]
 -\underline u\frac{\underline R+\underline u(1+\overline A)}
                      {\underline R+\overline A+\underline u}.
\]
\(I(A,R)/A\) は増加関数の平均で \(A\) に非減少、\(R\) に非増加。最後に引いた量は \(A\) に非増加、\(R,u\) に非減少である。コードの gain は角括弧の値に \(\beta\) を掛けたもの。

\(f_-(q)=f(q;d_-,\underline M)\) を (10) の関数とする。各点で真の \(f\) を上から抑える。実際、引数 \(q\) を固定して \(d=(\delta+CM)/\kappa\) に戻すと、分子は \(\delta,C,M\) に非増加で、分母の4分の1は
\[
             q\left[\frac{\delta}{\kappa}+\left(\frac C\kappa-\frac4{27}\right)M\right]
                  +\frac4{27}Md .
\]
ここで \(C/\kappa>4/27\) である。\(d_-\) を下に丸めても包含は正しく、分母の傾きが正であることを毎回検査する。\(f_-\) は \(q\ge0\) で非減少凸。正の側では一次式の二乗を正の一次式で割り、境界で値・傾きが0になる。

## 3　変数 \(z\) の両端からの収縮

\(q(b,z)=b(M+z)/(M+b)\) を考える。これは \(b\le z\) のとき \(M\) に非増加で、\(b\) については常に非減少である。従って \(M\) を先に下げ、次に \(b\) を上げて
\[
 q(b,z)\le v_+(b_+,z):=\frac{b_+(\underline M+z)}{\underline M+b_+},\qquad
 E_+(z)=\max\{0,f_-(v_+(b_+,z))-\underline C(1+z/\overline a)\}.
\]
\(E_+\) は凸である。(9) の最後の項は \(\overline M E_+(z)\) 以下。最初の二項 \(K(a+G)w-Bw\) に対しては (6) と (5) を別々に適用する。
\[
 \begin{aligned}
 K(a+G)w-Bw &\le s z,\qquad
       s=\sup_{u\in[\underline u,\overline u]}
                  \frac{\kappa U_+-P(1+\underline R)}{1-u},\\
 K(a+G)w-Bw
 &\le\kappa z+\kappa D_+(1-z/z_+)-\frac{P(1+\underline R)}{1-\underline u}z,
 \qquad D_+=\overline R+\overline u+\overline A(1-\overline u).
 \end{aligned}
\]
後者では \(G w\le(R+a+u)(1-W_0 w)\) と \(W_0w\ge z/z_+\)、および \(A\le1\) を使った。

各右辺の一次式に \(-\underline\delta+\overline M E_+(z)\) を足すと、真の \(z\) で非負となる二つの凸関数が得られる。係数の外向き丸めで上に広げた後も凸である。両端 \(l,h\) での上界 \(f_l,f_h\) を結ぶ弦が区間全体の上界となる。両方が負なら箱を除く。一方だけ負なら、例えば \(f_l<0\le f_h\) のとき
\[
                         z\ge l+(h-l)(-f_l)/(f_h-f_l)
\]
で縮める。この操作を交互に各2回行う。必要条件なので収束は不要で、折れ点も計算しない。

## 4　残った \(b,z\) の長方形

箱の内部で \([d_-,\min(\overline R,h)]\times[l,h]\) を使い、必要なら各軸を2または4等分する。隣接する区間の端点は同じ二進数。各長方形で \(b\le z,\ d_-<b,\ z<1+R\) を課す。残った範囲を \([b_0,b_1]\times[z_0,z_1]\) とする。
\[
 \begin{aligned}
 w_-&=z_0/\overline a,\qquad
 i_-=\max\left(w_-,w_-\frac{1+\overline R-b_1}{1+\overline R-z_0}\right),\\
 y&=\frac{1-b_0\min(1,i_-)/(\overline M+b_0)}{1+w_-},\qquad
 n_+=\frac{b_1}{\underline M+b_1},\qquad v_1=v_+(b_1,z_1).
 \end{aligned}
\]
比 \((1+R-b)/(1+R-z)\) は1以上で、\(R\) に非増加。従って \(y\ge c/(1+w),\ n_+\ge\rho\)。\(j=1\) のときは
\[
             y\min\{f_-(v_1),\ \kappa(z_1-b_0)(1-d_-/b_1)/(\underline M+b_0)\}
                        <\underline C
\]
なら (11),(12) と矛盾する。

\(j\ge2\) のときは
\[
 f_-(b_1)\le\underline C,\qquad
 (y+n_+) f_-\left(\frac{y v_1+n_+ b_1}{y+n_+}\right)<\underline C
\]
なら矛盾する。最初が (11) の適用条件を保証する。二つ目は、(11) の右辺の各係数を上に置き換え、\(L\) の一次性でまとめてから (10) を適用したものである。凸関数の値の平均をその平均点での値で上から評価する操作は使っていない。

全ての小長方形で矛盾を確認できないときは、外側の四変数のいずれかを両端込みで二分する。未解決での深度・回数制限、異常な分母、非有限値はいずれも失敗とする。全28本の二分木で節点数と葉数の関係も確認する。[記録](logs/active.txt) の総数は 3,050,016 節点である。
