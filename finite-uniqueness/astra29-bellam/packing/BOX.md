# 低い部分の二つの検査

[定理53](REPLACE.md) の記号を使う。数値計算は [通常の区間](../ARITHMETIC.md) による。式中の \(K\) は真の最悪オッズ、プログラムの変数 K は \(\kappa(p)=(101+89p)/25\) の上限である。どちらの計算にも [共通の上界](../single/TRIAL.md) の証明が要る。

## 1　平均費用をまだ動かす第一の検査

[rim.cpp](rim.cpp) は、無効な費用が一つ以上あれば、必ず \(R<(68/25)d\) となることを示す。ここで \(d=\delta/K\) であって \(D/K\) ではない。\(A,u,R,M,p\) の閉箱を二分する。初期範囲の根拠は [一括版の活性化](../single/ACTIVE.md) §§1–2 をそのまま使える。\(b>D/K\) の証明には今回は (P26) で全低費用を0にした場合と (P21) を使う。\(N_*=m-1\) としてよい。従って \(h=1/N_*=p/(1-p)\)。下線は下限、上線は上限を表す。

* \(C\ge C_0(A)=(1-h A)^{-1/h},\ W_0=(e^{h\Lambda}-1)/h,\ \Lambda=\log(1+a/(R+u))\) の下界は同所と同じ片側の多項式。無効な費用が多いほど有効な順位の上限には余裕がある。\(p=0\) は極限で評価する。
* \(\underline C=C_0(\underline A),\ \underline\delta=(\underline C-1)(1+\underline R)-\underline A(1-\underline u)\) を下から評価する。\(R<(68/25)\underline\delta/\overline\kappa\) を確認した箱は閉じる。残りは (P29) と [ACTIVATION](../ACTIVATION.md) (3),(5),(6) の両立を調べる。すべての箱は条件成立か矛盾のどちらかで閉じる。
* (P29) を \(K\) 倍した右辺は、\(K\) を上げ、\(\delta,C,M\) を下げると、外の \(M\) を別にして増える側になる。\(q\) を固定し \(e=(\delta+CM)/K\) と書けば、分母の4分の1が
  \[
     q[\delta/K+(C/K-1/4)M]+Me/4
  \]
  であり \(C/K>1/4\) である。プログラムの score は \(q\le\underline e\) で0、それ以外で (P29) の正の項の \(K\) 倍の上界。正の傾きの一次式で二乗を割る形で非減少、凸である。
* それ以外は [INACTIVE-BOX](../INACTIVE-BOX.md) §§2–3 と同じで、\(4/27\) を \(1/4\) に変更しても、\(b\le\min(R,z)\)、\(b(M+z)/(b+M)\) で先に \(M\) を下げてから \(b\) を上げる向き、最後の二つの弦の比較は変わらない。§4 の部分縮小の検査は行わない。

[記録](../logs/packing_rim.txt) は 7,729,719 節点。第一の検査は (P24) と (P30) のいずれにも依存していない。

## 2　第二の検査で使う利得上限

[replace.cpp](replace.cpp) では \(A,u,R,p\) の四次元を調べる。\(M\) や実際の \(b\) は要らない。\(j=1,2\) として \(h=p/(1-jp),\ \beta=(1-2h)/(1-h)\ge3/4\)。\(a=A(1-u),\ V_0=1+R,\ D_0=R+u+a\)。\(a+G\) の上限を \(U_0\) とする。[ACTIVATION](../ACTIVATION.md) (6) を次の一点だけ強くできる。末尾の減算額を
\[
         A u\max\left(\frac{R+u(1+A)}{R+A+u},\frac38\right)
\]
としてよい。実際、同所 §4 で \(p'\) を先行幅の和、\(v'=1-y_i,\ B_*=\beta (p')^2/2\) とおく。分子の二乗和をこの \(B_*\) で抑えた直後の各上限は
\[
 (1-v')\left(1+\frac{p'v'+B_*}{R+p'+v'}\right)
 =1+\frac{B_*}{R+p'}-
 v'\frac{R+(1+p')v'+B_*(1+1/(R+p'))}{R+p'+v'} .
\]
\(y=p'/(R+p')\) とすると、引く項の分数は \(v'=0\) で
\(1-y+\beta y^2(1+R+p')/2\ge\beta/2\)。ほかの \(v'\) ではこの値と \(1+p'\) の加重平均。従って \(3/8\) 以上である。元の減算との最大を**和を取った後で**使う。

第二の検査は以下を共通に使う。
\[
 \begin{aligned}
 &c\ge\underline c=\underline C/\overline\kappa,\qquad
 d\ge\underline d=\max(\underline\delta/\overline\kappa,25\underline R/68),\\
 &d/c\ge\rho=\underline\delta/\underline C,\qquad
 z\le z_+=\left.\frac{a}{W_0}\right|_{\overline A,\overline u,\overline R,\underline p}.
 \end{aligned}                                                               \tag{P34}
\]
\(d/c=V_0-(V_0+a)/C\) は \(C\) を \(C_0(A)\) まで下げた後、\(A,u,R,h\) の各々に非減少。\(A\) の微分には \((\log C_0)'\ge1\) を使う。下限の \(C_0\) を片側近似でさらに下げた後も、同じ下端で \(\underline\delta/\underline C\) を作ってよい。\(z_+\) の変数ごとの向きは第一の検査と同じ。\(z\) の下端は (P33) をまず \(w=0\) として、次いで \(w\ge\underline z/\overline a\) として更新する。

## 3　\(P\) の上限

\(z\) のある区間で \(\underline w=\underline z/\overline a,\ \overline w=\overline z/\underline a\) を使う。\(X\) の区間は \([\underline d,\overline R]\) またはその小区間である。(P32) の \(A_0\) は \((d,c,w,z)=(\underline d,\underline c,\underline w,\overline z)\) で上から評価する。\(X\) の端点からの通常の上界と、\(X\) に関する凹性からの接線上界を併用する。接点が \(\overline z\) 以上なら接線は使わない。

\(B_j,\lambda_j\) の下界には \(H\le\overline z-\underline X\) を使う。\((z+X)/(z-X)^2\) は \(z\) に減少、\(X\) に増加。\(c-\eta(X/d)\ge0\) によって、箱からの下限が負なら0に上げてよい。ここで初めて (P30) を使う。\(A_0\) の上限を \(a_0>0\)、\(B_j,\lambda_j\) の下限を \(b_0,l_0>0\) として、凹関数
\[
   t\left(a_0-\frac{b_0 t}{1-l_0 t}\right),\qquad t\le j(\overline R-\underline X)
\]
を最大化する。区間制限なしの正の最大化点と最大値は \(D_*=b_0+l_0 a_0\) を使い
\[
  t_*=\frac{a_0}{D_*+\sqrt{b_0D_*}},\qquad
                   \frac{a_0^2}{(\sqrt{b_0}+\sqrt{D_*})^2}.
\]
\(t\) の上限が確実に \(t_*\) 未満ならその上限を代入できる。これが pack。update は \(X\) の区間を覆い、上限 \(P_+\) を返す。これより先に (P33) の最初の式で \(A_0\) を粗く抑えた上限も使う。\(P_+\le0\) は \(P>0\) に反する。


## 4　\(d,c\) の上限と下からの比較

(P25) より \(d=P+w(a+G-cV_0)\)。[有効な利得の二つの上限](../ACTIVATION.md) (5),(6) から
\[
 w(a+G-cV_0)
 \le \min\left(
 z\,\frac{U_0/A-(C/A)V_0/K}{1-u},\
 D_0(1-z/z_+)+(1-cV_0/a)z
          \right).                                                         \tag{P35}
\]
右辺の一つ目では \(C/A\) を [第一の検査と同じ下限](../INACTIVE-BOX.md) にする。二つ目は \(D_0\) に非減少で、\(cV_0/a=(C/A)V_0/(K(1-u))\)。これが slope と plain を使う上限 slack である。\(P_++\mathrm{slack}<\underline d\) なら不可能。さらに
\[
  (1+w)d=P+w(a+G-(V_0+a)/K),\qquad
  c\le\frac{\overline U_0+P_+/\underline w}{\underline V_0+\rho/\overline w}.
\]
最初は \(cV_0=d+(V_0+a)/K\) を使った。この最初の右辺を上から評価するには、(P35) と同様に、一つ目の分子の減算を \((V_0/A+1-u)/K\) まで、二つ目の \(cV_0/a\) を \((1+V_0/a)/K\) までにする。これが ch と br の二つの係数。\(1+w\) で割るとき分子の上限が負なら元々矛盾する。こうして \(d,c\) の上限が出る。

ある箱で得た上限を \(\overline d,\overline c\) とする。[置き換え](REPLACE.md) の下限を次のように評価する。

* 一つの費用の (P27) では \(b'=\underline R,\ t=\sigma(\underline R-\overline d)\)、\(\sigma=7/16\) または \(3/16\) を使う。真の \(q\) は \(1+R-\underline R\ge1\)。従って \(M'\le\underline R t/(1-t)\) を代入できる。また \(z\le V_0\) より \((z-\underline R)/q\ge z-R\ge0\)。\(N_1\) は \(\overline c,\overline d\) と \(M'\) の上界から下から抑える。
* 二つの費用の (P28) では \(t=(9/16)(\underline R-\overline d)\)、末尾は実際の \(R\) に置く。\(M'\) の式で \(R\) の区間をそのまま使い、得点を下から抑える。\(z-R\) は (P33) により負の下限を0に上げられる。
* いずれも条件を満たさない試験値は使わない。最後に \(\underline w\) を使うのは、得点を下げ、費用項を上げた後の \(w\) の係数が非負と確認できた場合だけである。従って得られた下界が \(P_+\) を超えれば矛盾する。

各 \(z\) 区間でこの検査を行う。必要なら \(d\) 区間をさらに分割し、各部分の下端で update を、上端で lower を使う。全ての分割で隣の区間の端点を同じ二進数にし、外側の \(A,u,R,p\) は二分木で覆う。打切りで未解決の箱があれば異常終了する。分割の個数、軸、接点は任意に選べる。最終的に [記録](../logs/packing_replace.txt) の通り、外側節点は \(j=1\) で 358,685、\(j=2\) で 2,103,091。両方とも全て閉じた。

## 5　再現

astra29-bellam 直下で実行する。比較上限と [ACTIVATION](../ACTIVATION.md) §4 に用いる [contact.py](../contact.py) の最初の反復の確認も含めると次の通り。

~~~sh
python3 -B single/verify.py single/certificate.json
python3 -B contact.py
python3 -B packing/check.py
python3 -B packing/run.py
python3 -B packing/run.py mp
python3 -B packing/run.py dyadic
python3 -B packing/run.py san
~~~

最初の比較上限の係数は [試験階段](../single/TRIAL.md) に従って復元できる。最後の三行は任意の再検査で、[別処理系](../logs/mp/packing_replace.txt)、[整数による33,857,656,869件の端点検査](../logs/dyadic/packing_replace.txt)、[サニタイザ](../logs/packing_replace_san.txt)。数値検証の前提は [算術](../ARITHMETIC.md) と [整数の端点照合](../DYADIC.md) にある。これらは (P1)–(P35) の解析的推論そのものの機械検証ではない。

