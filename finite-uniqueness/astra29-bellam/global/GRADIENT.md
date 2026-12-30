# 全段数・全領域での最良の勾配不等式の桁

## 1　定理17

[定理16](DESCENT.md) の \(f=\mathcal K,\ f_*=K_m,\ E=\log f,\ \sigma,\ {\cal D}_m\) を使う。絶対定数 \(c,C>0\) があり、全ての \(m\ge1\) で
\[
 \boxed{\qquad
 \frac c{m^2}\ \le\
 \inf_{z\in{\cal D}_m,\ z\ne z_m}
      \frac{\sigma^2}{1-f_*/f}
       \ \le\ \frac C{m^2} .\qquad}                                         \tag{PL}
\]
上限は最小点の任意に小さい近傍でも成立する。この定理は、幅の順序も初期値のオッズの上限も要求しない。特に定理16の連続時間の方法では
\[
              f(t)-f_*\le \exp(-ct/m^2)(f(0)-f_*) .
\]
全ての初期値について前の係数を1とするこの指数率は、段数について定数倍まで最良である。実際、\(t=0\) で微分すれば使える率は (PL) の中央以下である。絶対定数の数値や、離散化での刻みの段数依存性は求めない。

## 2　下限を示すべき列

上限は [定理16](DESCENT.md) (D4)。下限に反する列を仮定する。固定した \(m\) は同定理 (D1) で除けるから
\[
        m\to\infty,\qquad m\sigma=o\big(\sqrt{1-f_*/f}\big).
\]
特に \(m\sigma\to0\) である。[補題17a](ESCAPE.md) と [補題17b](SMALL-GRADIENT.md) から
\(\theta=(r,A)\to\theta_*,\ \mu=\max a_i\to0,\ f\to K_\infty\) である。ここからの議論には、幅を減らす方向の費用と増やす方向の費用が違うことが重要である。

[LIMIT](../LIMIT.md) (L6)–(L8) の \(B_\theta,I_\theta\) を用い、単位区間上の座標を
\[
 b_i=I_\theta^{-1}\int_{q_{i-1}}^{q_i}\sqrt{B_\theta(s)}\,ds,\quad
 s_i=\sum_{j\le i} b_j,\quad q_i=\Psi_\theta(s_i)
\]
とする。\(a_i\asymp b_i\)、\(V=\sum(b_i-1/m)^2\)、\(e=|\theta-\theta_*|^2+V\)。\(b_i=0\) も許す。\(e\to0,\ \mu=O(1/m+\sqrt V)\) である。[STABILITY](../STABILITY.md) §§3–4 は連続性により幅0のある場合にも有効である。特に
\[
     D_m=O(e+m^{-2}),\qquad 1-f_*/f=O(e+m^{-2}).                              \tag{P1}
\]
\(D_m\) は両端と幅を合わせた二乗距離。

## 3　積分座標で等間隔に動かす

実の点から、次の曲線の \(\lambda=0\) での速度を取る。
\[
 \theta(\lambda)=(1-\lambda)\theta+\lambda\theta_*,\quad
 b_i(\lambda)=(1-\lambda)b_i+\lambda/m,\quad
 a_i(\lambda)=\Psi_{\theta(\lambda)}(s_i(\lambda))-
                   \Psi_{\theta(\lambda)}(s_{i-1}(\lambda)).
\]
和は常に \(A(\lambda)\) である。以下の微分可能な形の余項を使う。
\[
 f(\lambda)=K_c(\theta(\lambda))
 + I_{\theta(\lambda)}^2\big(1/m+(1-\lambda)^2 V\big)+R(\lambda),\qquad
               |R'(0)|\le C_1(1/m+\sqrt V)(1/m+V).                            \tag{P2}
\]
値の近似だけから微分してはいない。次にこの点を証明する。

### 余項に対する一変数のコーシー評価

\(\Psi_\theta\) と \(I_\theta\) は \(\theta_*,[0,1]\) の固定複素近傍に正則に延びる。実際 (L7) は正の実区間上の正則関数の積分で、\(B_\theta\) に正の一様下限がある。平方根の実の正の枝を選ぶ。積分写像の導関数が0でないので、端点も含めて正則逆写像定理とコンパクト性を使える。局所の逆は実区間で一致し、近傍を少し縮めれば同じ正則関数として使える。

\(|s_i-i/m|\le1\) なので、十分小さい固定した複素円板 \(|\lambda|\le d_0\) で、幅は
\[
 |a_i(\lambda)|=O(b_i+1/m),\qquad
 \sum |a_i(\lambda)|=O(1),\quad
 \sum |a_i(\lambda)|^2=O(1/m+V),\quad
 \max |a_i(\lambda)|=O(1/m+\sqrt V).
\]
\(q_i\) は実部が正の固定近傍にある。この状況で (L6) の誤差を
\(O(\max |a_i|\sum |a_i|^2)\) とできる。確認のため複素数での導出を記す。

* [補題17b](SMALL-GRADIENT.md) §4 の (N3) と同じく、逆向きの引数は有界、複素の全重みの絶対値和も有界、各段の分母の絶対値は一様に0から離れている。ここでは幅の最大が0に近づくので、\(q+a(1-t)\) の非消滅は \(q\) の実部の下限から直接従う。\(S=\sum|a_i|^2,\ M=\max|a_i|\) とする。[SCALAR](../SCALAR.md) (5)–(6) は代数恒等式と正則な積分であり、非根質量と第一モーメントの連続比較の誤差は \(O(S)\)。第二モーメントは \(T_{i-1}=(1-a_i)^2 T_i+2a_i E_i+O(|a_i|^2)\) から同様に \(O(S)\)。誤差を伝播する係数の積は絶対値が \(\exp(O(\sum |a_i|))\) 以下である。
* よって同 (6) の局所誤差は (L7) の関数で \(a_i^2\psi(q_{i-1})/q_{i-1}^2+O(|a_i|^2 M)\) となる。ここで \(S\le M\sum|a_i|=O(M)\) である。任意の部分積 \(\prod(1-a_j)\) と \(\exp(-\sum a_j)\) の差は \(O(S)\)。折れ線の各区間で正則関数を片端の値で積分すると誤差は \(O(|a_i|^2)\) であり、全行程で \(O(S)\) である。原始関数があるので積分は経路に依存しない。したがって (L6) の和の交換と分子・分母の展開の誤差は \(O(MS+S^2)=O(MS)\)。連続の \(G_c\) が0から離れるため離散の \(G\) も同様。
* \(I_\theta^2 b_i^2=a_i^2 B_\theta(q_{i-1})+O(|a_i|^3)\)。これを足して \(\sum b_i(\lambda)^2=1/m+(1-\lambda)^2 V\) を使うと円板上の \(R\) の絶対値が (P2) と同じ定数倍で囲える。円板半径が段数に依らないのでコーシーの評価により (P2)。

### 降下の大きさと方向の費用

\(K_c\) の極小点は非退化であり \(I_\theta>0\) である。(P2) を微分して
\[
        -\dot f\ \ge\ c_2 e-C_2/m^2 .                                          \tag{P3}
\]
実際 \(I_\theta^2\) の微分項は \(O(|\theta-\theta_*|(1/m+V))\)、誤差は (P2) の右辺である。\(V\) に \(o(1)\) を掛けた項を吸収し、\((|\theta-\theta_*|+\sqrt V)/m\) は平方完成で \(e\) の任意に小さな定数倍と \(O(1/m^2)\) の和に抑える。

[補題17a](ESCAPE.md) (E2) の方向の費用を調べる。\(\Psi_\theta'\) を単位区間上に引き戻した平均で \(a_i=b_i\int_0^1\Psi_\theta'(s_{i-1}+x b_i)\,dx\) と書くと
\[
 \dot a_i=L_i(1/m-b_i)+O\left(a_i(|\theta-\theta_*|+\sqrt{mV})\right),
 \qquad 0<c_3\le L_i\le C_3 .
\]
実際、\(\max|\dot s_i|\le\sqrt{mV}\)。幅0では速度は正である。幅を減らす項では \(b_i>1/m\) のときだけ主項が負になり、
\[
     (\dot a_i)^-/a_i\le C_4\left(m|b_i-1/m|+|\theta-\theta_*|+\sqrt{mV}\right).
\]
正の速度を \(1-a_i\) で割った値にも同じ上限が使える。二乗和を取り \(r\) も合わせると (E2) の平方根は \(O(m\sqrt e)\) である。よって \(e\ge M_0/m^2\) で \(M_0\) が十分大きければ (P1),(P3) により
\[
           \sigma\ge c_4 \sqrt e/m\ge c_5\sqrt{1-f_*/f}/m .
\]
これは反例列の条件に反する。

## 4　最小点まで距離が \(O(1/m)\) の範囲

残る場合は (P1) から \(D_m=O(m^{-2})\)。定理4の (S1) と [その証明](../STABILITY.md) §4 の三次導関数上限 \(O(\sqrt m)\) により、直線 \(z+\lambda(z_m-z)\) の初速度について
\[
       -\dot f\ge c_6 D_m,\qquad 1-f_*/f\le C_6 D_m .
\]
実際、\(D_m\) の平方根を長さとした単位方向での二階微分の変動は \(O(1/\sqrt m)\) であり、最小点での一階微分は0。

この方向で幅を減らすときは最初の幅が \(a_i\ge a_i^{(m)}\ge 1/(5m)\) を満たす。増やすときの分母 \(1-a_i\) と \(r\) は0から離れる。従って (E2) の平方根は \(O(m\sqrt{D_m})\) 以下。最小点以外なら \(\sigma\ge c_7\sqrt{D_m}/m\) であり、やはり矛盾する。これで (PL) が証明された。

## 5　検証の範囲

定理13、定理16と [安定性の定理4](../STABILITY.md) を使う。新たな区間検査は補題17bでの連続問題の高いオッズの排除だけである。親ディレクトリで実行する。

    ./continuum.sh
    python3 -B mpverify.py --continuum
    python3 -B dyadic.py continuum

[通常版](../logs/continuum.txt)、[MPFR](../logs/mp/continuum.txt)、[二進有理数による検算](../logs/dyadic/continuum.txt) は同じ範囲を排除した。補題17a は (E2) で測った片側の費用に関する議論であり、変数を尺度変換しただけの通常勾配に同じ不等式を主張しない。

    python3 -B transport_test.py

[有理数による照合](../transport_test.py) は、全接頭和での独立な方向微分と、(E4)–(E6) および (E8) で使う重み・変位の微分を照合する。幅0、1に近い幅、小さい \(r\) も含め、[35例・140列・4,940回の分岐](../logs/transport.txt) で一致した。漸近不等式や段数に依存しない定数の存在は有限例から推定していない。
