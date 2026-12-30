# 定理39　売り手も選び直したときに下がる量

[定理38](EXACT.md) と同じ条件で、\(n=2^{m-1}\) とする。売り手を \(F_m\) に固定した最適値と、点数を決めて売り手まで選び直した最適値を比べる。固定したときの保証値の増分を
\[
       p_m=\inf_{\#\operatorname{supp}\pi\le n}\Gamma(F_m,\pi)-\gamma_{m+1}
\]
とする。[定理37](LAST.md) により両方で増分の先頭項が一致する。次の式は、差に対して初めて消えない項である。

## 1　結論

\(\beta,v_0=1/\beta,F=3\log\beta-\log q,\lambda_0=\int_r^Q Fv_0\) は [式 (Q27)](PHASE.md) の記号である。\(K^{[1]},\gamma^{[1]}\) は [最適値の展開](../differences/PROOF.md) の \(1/m\) の係数である。
\[
 \begin{gathered}
  V_0=\int_r^Q(F-\lambda_0)^2v_0\,dq,\qquad
  \boxed{\quad
      \gamma_{m+1}+p_m-\gamma_{m+1,n}\ \sim\
         \frac{V_0}{4\gamma^{[1]}}\,m^3p_m^2 .
  \quad}                                                                  \tag{J29}\\
   V_0=0.01829881855278879917\ldots,\qquad
   \frac{V_0}{4\gamma^{[1]}}=0.03252619174311096564\ldots .
 \end{gathered}
\]
[256ビットの区間](../logs/quant_phase.txt) と [384ビットの区間](../logs/mp/quant_phase.txt) は (Q27) と同じ計算から求めた。\(v_0\) に関する分散が現れる。\(F(r)\ne F(Q)\) は \(\beta\) の両端の値からも分かるので \(V_0>0\)。

## 2　座標とヘッセ行列

\(\theta=(r,A)\)、\(\theta_*\) はその極限最適値とし、[極限の式 (L7),(L8)](../LIMIT.md) で
\[
   \omega_\theta(q)=\sqrt{B_\theta(q)}/I_\theta,\quad
   T_\theta(q)=\int_r^q\omega_\theta,\quad \Psi_\theta=T_\theta^{-1},
   \qquad \xi_i=T_\theta(q_i)-T_\theta(q_{i-1}).
\]
\(\sum\xi_i=1\)。以下は座標 \((\theta,\xi)\) で、幅の変分の空間を \({\bf1}^\perp\) とし、各成分に通常のユークリッドノルムを使う。\(h=1/m\) である。

まず \(I_{\theta_*}^2=K^{[1]},\ \omega_{\theta_*}=v_0\) を確認する。第一式は [式 (S3)](../STABILITY.md) と展開の係数の一致による。第二式について、[幅の近似](PHASE.md) §2 により、最適階段 \(z_m\) では \(\theta_m=\theta_*+O(h),\ \xi_i=h\beta(q_{i-1})\omega_{\theta_*}(q_{i-1})+O(h^2)\)。ここで必要なら \(\theta_*\) の関数を両端の少し先まで滑らかに延長する。[式 (S2),(S3)](../STABILITY.md) から \(\sum_i(\xi_i-h)^2=O(h^2)\) なので
\[
        h\sum_i(\beta(q_{i-1})\omega_{\theta_*}(q_{i-1})-1)^2=O(h).
\]
左辺は \(v_0\,dq\) に関する二乗積分に収束する。連続性と正の密度から主張が従う。特に \(\xi_i=h+O(h^2)\) 一様である。

これらの座標で \(z_m\) における \(\mathcal K\) のヘッセ行列を \(H_m\) とすると、作用素ノルムについて
\[
          H_m=\begin{pmatrix}
               \nabla^2 K_c(\theta_*)&0\\
                0&2 K^{[1]}{\rm Id}_{{\bf1}^\perp}
             \end{pmatrix}+o(1).                                         \tag{J30}
\]
右下は増大する次元の単位行列である。以下、(J30) の二階微分の根拠を詳しく示す。

### 複素近傍での剰余

単位方向で半径 \(\eta/\sqrt m\) の複素円板を取り、\(\eta>0\) を小さく固定する。累積 \(\sum_{j\le i}\xi_j\) のずれは最大 \(\eta\)。\(\Psi_\theta\) は \([0,1]\) の固定の複素近傍に \(\theta\) とともに正則に延長できる。実際、(L7) の各関数は区間を含む複素近傍で正則であり、\(B\) は正なので平方根の枝を選べる。逆写像は \(\omega_\theta\) の正の下限と、コンパクトな実区間で正則な局所逆を貼り合わせることで得られる。よってこの円板で
\[
 \sum|a_i|=O(1),\quad
  S=\sum|a_i|^2=O(1/m),\quad \mu=\max|a_i|=O(m^{-1/2}),\qquad
             q_i=\Psi_\theta\left(\sum_{j\le i}\xi_j\right)
\]
で、全ての \(q_i\) は実部が正の固定領域にある。

この範囲で
\[
       \mathcal K(\theta,\xi)
           =K_c(\theta)+I_\theta^2\sum_i\xi_i^2+O(m^{-3/2})                 \tag{J31}
\]
が正則関数の評価として成立する。実の誤差限をそのまま微分しているわけではない。[式 (S6)](../STABILITY.md) の証明と同じく、複素引数と経路の重みの絶対値和は \(\exp(O(\sum|a_i|))=O(1)\) で抑えられる。接尾の最初の二つのモーメント \(H_i,E_i\) は連続側と \(O(S)\) しか違わない。二次の \(T_i\) についても、[式 (L6) の証明](../LIMIT.md) の漸化式の誤差は \(O(|a_i|^2)\)、伝達係数の絶対値は \(1+O(|a_i|)\) なので同じ評価である。各分母は0から離れ、\(G_c\) には正の実部の下限がある。

従って同所の \(e_i\) の展開の局所誤差は \(O(|a_i|^2(\mu+S))\)、伝播の積の指数近似の差は \(O(S)\)。和と積分の差には複素の折れ線上の各区間で \(O(|a_i|^2)\) を使う。積分は原始関数を持つ。\(C\) の対数の三次以降は \(O(\mu S)\)。従って (L6) の二次項以外は \(O(\mu S+S^2)\)。ここで \(S,\mu\) の評価には絶対値を使い、二次項そのものには \(a_i^2\) を使う。最後に \(I_\theta^2\xi_i^2=B_\theta(q_{i-1})a_i^2+O(|a_i|^3)\) なので (J31) が得られる。

コーシーの評価を適用すると、剰余の二次微分は単位方向に対し \(O(m^{-1/2})\)。\(I_\theta^2\sum\xi_i^2\) の \(\theta\) を含む二次微分は \(O(m^{-1/2})\) 以下である。従って (J30) が従う。両ブロックは正定値で、逆のノルムも一様に有界。[定理4](../STABILITY.md) で仮定した曲率とは別に、ここでは主要部の極限まで明らかにした。

## 3　小さい加算項の対数の勾配

\(Z=(\theta,\xi)\) での勾配を用いて
\[
  l_m=\nabla_Z\log\delta(z_m),\quad
  F_i=F(q_{i-1}),\quad \overline F_m=m^{-1}\sum_i F_i .
\]
この節で \(F_i\) は売り手の累積確率ではない。すると
\[
 \left\|l_m-\left(0,\big(-m(F_i-\overline F_m)\big)_{i=1}^m\right)\right\|
                 =o(m^{3/2}),\qquad
      m^{-3}\|l_m\|^2\longrightarrow V_0.                                  \tag{J32}
\]
これを証明する。単位方向での微分に点を付け、\(z_i'=\sum_{j\le i}\dot\xi_j,\ z_0'=z_m'=0\) と書く。以下 \(z_i'\) は累積の変分だけを指す。\(t_i=\sum_{j\le i}\xi_j\) として
\[
 \max_i|z_i'|\le\sqrt m,\qquad
 \dot q_i=\Psi_\theta'(t_i)z_i'+O(|\dot\theta|),\qquad
 \dot a_i=O(|\dot\xi_i|+h|z_{i-1}'|+h|\dot\theta|).
\]
ゆえに \(\sum|\dot a_i|=O(\sqrt m)\)、\(\|\dot a\|_2=O(1)\)。

[式 (Q25)](PHASE.md) と (J1) の対数から、まず
\[
         \frac{d}{dt}\log\delta
             =\sum_{i=1}^m\left(3\dot a_i/a_i-\dot q_i/q_i\right)+O(m)      \tag{J33}
\]
である。左辺の \(t\) は方向微分のパラメータである。誤差を説明する。対数には (Q26) の三つの例外幅の項が残り、微分は各々 \(O(m)\)。また \(u_i/a_{i+1}=1-u_{i+1}\) の項は \(\sum|\dot u_i|=O(\sqrt m)\) で抑えられる。これは再帰を微分して絶対値を足した評価である。\(q_i-a_i u_i\) を \(q_i\) に直す対数の微分は、合計で \(O(h\sum(|\dot u_i|+|\dot a_i|)+mh^2\sqrt m)\) 以下である。残りの \(q_m,d,1+r,L,1-a_{m-1}\) の対数の微分は \(O(\sqrt m)\) 以下でよい。特に \(L=x-g\) の \(g\) の対数微分は \(O(m^{3/2})\) 程度まであっても、微分そのものには \(g\) が掛かる。最後に \(G\) の微分も §2 の複素円板とコーシー評価で \(O(\sqrt m)\)。\(M_{m,0}\) は (J1) で根の重みを1とするため消えている。

\(a_i/\xi_i=\int_0^1\Psi_\theta'(t_{i-1}+v\xi_i)\,dv\) だから
\[
 \begin{split}
   \frac{\dot a_i}{a_i}
    &=\frac{\dot\xi_i}{\xi_i}
      +(\log\Psi_\theta')'(t_{i-1})z_{i-1}'
          +O(h|z_{i-1}'|+|\dot\xi_i|+|\dot\theta|),\\
    \frac{\dot q_i}{q_i}
    &=(\log\Psi_\theta)'(t_{i-1})z_{i-1}'
          +O(h|z_{i-1}'|+|\dot\xi_i|+|\dot\theta|).
 \end{split}
\]
\(\sum \dot\xi_i/\xi_i=\sum(1/\xi_i-m)\dot\xi_i=O(\sqrt m)\)。\(\theta_m=\theta_*+O(h)\) なので
\[
  l_m\cdot \dot Z=\sum_i \mathcal F'(t_{i-1})z_{i-1}'+O(m),\qquad
  \mathcal F(t)=3\log\Psi_{\theta_*}'(t)-\log\Psi_{\theta_*}(t)
                          =F(\Psi_{\theta_*}(t)).
\]
\(\mathcal F'(t_{i-1})=m(\mathcal F(t_i)-\mathcal F(t_{i-1}))+O(h)\) 一様である。和の部分積分と \(z_0'=z_m'=0\) から
\[
 l_m\cdot\dot Z=-m\sum_i\mathcal F(t_i)\dot\xi_i+O(m)
               =-m\sum_i(F_i-\overline F_m)\dot\xi_i+O(m).
\]
最後の置換では一様な \(O(h)\) の差に \(m\sum |\dot\xi_i|\) を掛けた。以上は単位方向に一様である。リーマン和による二乗平均の極限も合わせて (J32) が得られた。

## 4　真の最小点の変位と値

\(Z_m^-,Z_m\) を二つの最適階段の \((\theta,\xi)\) 座標とする。\(Z_m^--Z_m=O(\sqrt{\delta_m})\) は [式 (S4) の証明](../STABILITY.md) の変数変換による。この二点を結ぶ線分でも (J30) の近似は一様である。(J31) の複素円板の評価が同じであり、中心の変位は任意の固定べきの逆数より小さいからである。ここでの座標で (J26) の一様評価も使える。実際、\(\Psi_\theta\) とその固定次数の微分は一様有界で、累積の方向微分による因子は高々 \(\sqrt m\)。従って (J26) の多項式の次数を変えれば足りる。

\(\mathcal K^-\) の停留式を線分で積分し、(J30) の二つのブロックの逆が一様有界であることを使うと
\[
       Z_m^--Z_m=-\delta_m H_m^{-1}l_m+o(\delta_m m^{3/2}).                \tag{J34}
\]
特に \(\xi_i^--\xi_i\) の列は、二乗平均の平方根で
\[
        (\xi_i^--\xi_i)_{i=1}^m=
           \frac{m\delta_m}{2 K^{[1]}}(F_i-\overline F_m)_{i=1}^m
                                     +o_{\rm rms}(m\delta_m).              \tag{J35}
\]
両端はこの変化の先頭項を担わない。

同じ線分上のテイラー公式により
\[
 \begin{aligned}
 \mathcal K^-(z_m)-\mathcal K^-(z_m^-)
     &=\tfrac12\delta_m^2\,l_m^\top H_m^{-1}l_m+o(\delta_m^2 m^3)\\
     &\sim \frac{V_0}{4K^{[1]}}\,m^3\delta_m^2 .
 \end{aligned}
\]
\(p_m\sim\delta_m/(1+K_\infty)^2,\ \gamma^{[1]}=K^{[1]}/(1+K_\infty)^2\) であり、左辺に対応する厚生比の差には \(1/(1+K_\infty)^2\) が掛かる。これで (J29) が従う。極小の差を、丸めた二つの保証値の減算で求めてはいない。
