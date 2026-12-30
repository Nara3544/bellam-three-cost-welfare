# 得点の上昇と最初の抜けの排除

[比較問題の正準検査](ACTIVATION.md) に続く。[通常の先頭の証明](../CONTACT.md) の記号と式番号を使う。等号高値を1、根の重みを1とした。\(f=F_0,\ B=1/f,\ Y_i=F_i(1-c_i)/f,\ x=\max_iY_i,\ s=1-x,\ Z=\sum a_iY_i,\ A=\sum a_i\)。ここでの \(Z\) は売り手の補正ではない。比較問題の売り手平均は \(\widehat M=M(F)+J(F)\)。

## 1　低い価値のモーメント

活性化から \(0<s<c_1,\ \widehat M<Kfs\)。通常の平均でも \(M(F)<\kappa fs\) が (V6) から従う。高値の等号は
\[
 \sum_i f_i(1-c_i)n(\theta_i(1))=1+J(F)\ge1-\varepsilon .
\]
従って \(Z\ge B/(1+\kappa)\)。\(Y_m\) には (V5),(V6) により (C2) と同じ下限が使える。流れの相殺と分母 \(E\) は不変だから、(C1)–(C3) およびその帰結 \(B<2.718,\ A<1\) が成立する。

ここで \(\kappa=4.55\) と緩める。\(e^A\le B\le(1+\kappa)Z\le(1+\kappa)A\) より \(A>.22\)。従って (C2) と \(Y_m<1\) より
\[
  .18<H<\kappa/(B-1)-1<20,\qquad
  1+r=1/x\le(1+\kappa)A/e^A,\quad r<2A .
\]
最後は \((1+2A)(1+A)>(1+\kappa)A\) から従う。\(H\) は全非根の総重量で、下限は \(H\ge Z\ge B/5.55\)。

(C4) の上限を次まで強くする。
\[
             \mathcal L=\sum_{v\ne1} w_v\frac{v-s}{1-v}<19/20.             \tag{V8}
\]
仮に \(\mathcal L\ge t=19/20\) なら、(C4) の前の \(\mathcal L\le x(B-1)-sH\) より \(B\ge1+t,\ s\le(B-1-t)/(B-1+H)\)。\(B\) を \(1+t\) から幅 \(1/100\) の77区間で覆う。区間 \([b,b']\) で \(h=b/5.55\) と置いてから
\[
 y=\frac{b(1+h)}{5.55+h},\quad S=\min\left(1-y,\frac{b'-1-t}{b'-1+h}\right),
 \qquad z=\max(b/5.55,b-1-\kappa S)
\]
とする。\(H\ge h\) なら \(Y_m\ge y,\ s\le S,\ Z\ge z\)。\(y\ge1\) または \(b-1-\kappa S>(1-S)\cdot .368b'\) なら矛盾。そうでなければ (C3) により \(u=z/(z+2(1-y))\) として \(h\) を \(2(u+u^3/3+u^5/5)\) の小数第4位までの切捨てまで上げられる。[有理数計算](contact.py) では最多15回の更新後に全て矛盾した。

## 2　等利潤部分の得点の傾き

先頭の何段かの \(Y_i\) が \(x\) に等しいとする。後で途中の費用を下げて抜けを埋めた売り手にも適用する。費用を下げるときは売り手が確率順序で小さくなるため、\(\widehat M\) は通常の平均減少幅の少なくとも \(1-\varepsilon\) 倍だけ減少する。従って \(\widehat M<Kfs\) を保つ。以下、補正後の売り手も含め、同じ \(f,x,r,A\) で
\[
 d=M(F)/(fx),\qquad \widehat d=\widehat M/(fx).
\]

各物理区間の行を \(M_i(t)=K+W_i(t)/(r+p_i+t)\) とし、\(W_0=-\widehat d\) とする。\(X=p_i+t\le A<1\) で [式 (B5) の証明](../BASE.md) の帰納法を使うと
\[
 (r+X)^2 M_i'(t)
   \ge\widehat d-\tfrac14 K(r+X)[X^2/2+t^2(X-1/2)].
\]
この式を \(i\ge1\) に使い、最初の行には直接 \((r+t)^2M'_0=\widehat d\) を用いる。通常の \(d\) には [費用和の下限](../CONTACT.md) §3 がそのまま使え、
\[
 \frac{4d}{r+X}\ge 2X+2X^2/3+2e^Xt^2/X\qquad(X>0).
\]
\(2X+2X^2/3\ge(8/3)X^2,\ e^X/X\ge e\) より、引いた項は \(d\) の .86 倍以下である。これは \(3\cdot4.55/16<.86,\ 4.55/(4e)<.86\) から出る。また
\[
 \frac{d}{(r+X)^2}\ge\frac{rA+A^2/2}{(r+A)^2}
 =\frac12\left(1-\frac{r^2}{(r+A)^2}\right)\ge\frac5{18}.
\]
従って帰納的に
\[
 M_i'(t)\ge(1-\varepsilon-.86)\cdot5/18>.035,\qquad
 \Delta_i^n=M_{i-1}(a_i)-M_{i-1}(0)>.035a_i .                             \tag{V9}
\]
ここでの導関数は行の座標についてである。\(n\) は先頭部分で走行最大値の上端を選ぶ。\(\widehat d<Kr\) により、帰納法の開始で正の得点がある。各区間での \(E^2 n'\) の単調性と接合点での飛びの公式も、定数を \(\widehat M\) にした同じ微分で成立する。

## 3　最上位の抜けを埋める

[通常のブロックの修正](../CONTACT.md) §4 と同じ \(p,\ldots,j\) を取り、\(z_i=1-xP_i,\ \widetilde c_i=z_i\) とする。新しい売り手では前節を \(z_j\) まで使える。通常の平均の減少幅を
\[
 U(1)=\sum_{i=p}^j f_i(c_i-z_i)\le
       fx\sum_{p\le i<h\le j}a_i a_h
\]
と書く。補正の変化の絶対値は \(\varepsilon U(1)\) 以下。

比較問題の新しい正準留保分布を用い、旧売り手の木の買い手で損失から補正後の最善厚生の \(\lambda=1/(1+K)\) 倍を引いた量を \(\lambda\) で割って集計する。旧売り手では非負、新売り手では非正である。低い価値での上端の移動に対する積分評価は、\(\widetilde n(t)\ge K-\widehat{\widetilde M}/\widetilde E(t)\) と \(\widehat{\widetilde M}<Kfs\) により同じである。子以外の差の通常部分は
\((K-\widetilde n(v))U(v)+U(1)\ge0\)。補正による追加の差は、根も含めて各点で \(J(F)-J(\widetilde F)\)。従って集計の増加は少なくとも
\[
 fx(1-\mathcal L)\sum_{p\le i<h\le j}\Delta_i^n a_h
       -\varepsilon(1+H)U(1)
   \ \ge\ fx\left[\frac{.035}{20}-21\varepsilon\right]
                           \sum_{p\le i<h\le j}a_i a_h>0 .
\]
矛盾である。従って最大利潤を持つ正費用は必ず先頭の \(1,\ldots,l\) となる。

