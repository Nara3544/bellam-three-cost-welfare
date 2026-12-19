# FIRST_DELETION 独立監査

## 判定

加法的指数上界の証明は、記載された ordered cone と固定された hazard の範囲で妥当と判断する。主要な条件は $0<t<1$, $s=1-Y_1>0$, $Y_i\le Y_1$, $a_i\in(0,1)$。ただしこれは閾値木の条件付き比較であり、raw threshold の一般的適用を正当化するものではない。

## 照合した定義・不等式

`DIAGONAL_TELESCOPING.md` の木では根以外の子ランクが親ランクより小さく、各語の長さは高々 $m-1$。seller の $f_i=q a_i/P_i$, $E(v)=\sum f_l(v-c_l)^+$。短縮後の第一質点削除で $c_1'=s$、元の $c_1=t+(1-t)s$ となり、写像 $T(x)=t+(1-t)x$ は $T(0)=t$ ではなく、実際には記載どおり root-preserving かどうか要注意である: 原点コストは両 seller で 0 なので $T(0)=t$ となり、全点에 대한「値とコスト가 $T$ で移る」主張はそのままでは成立しない。

この一点は重大な欠陥で、根は 1 で固定されても、コスト 0 を含む 첫 seller atom은 shortened zero atom과 일치하지 않는다. 따라서 단순 affine 변환만으로 matched seller masses / edge denominators 비교가 따라오지 않는다. 문서가 이후 식에서 root 및 $E$를 별도로 보정하므로 식이 우연히 성립할 수 있으나, 증명 문구는 correspondence로 그걸 입증하지 못한다.

상대적으로, additive bound 자체의 조합론은 맞다. 짧은 edge에서 분자는 $q'a_iY_i$ 이하, 분모 $E'(x)\ge q's$이면 conditional edge 비율은 $a_iY_i/s$ 이하이다. 각 depth-$d$ 단어는 서로 다른 감소 rank subset에 대응하므로 가중치 합은 elementary symmetric sum이고 $\le X^d/d!$이다. 경로의 누적 손실 상한 $1-(1+\delta)^{-d}\le d\delta$도 맞고, 합은 $\delta X e^X$가 된다. 다만 이는 각 단계의 edge ratio 및 경로 대응이 유효하다는 전제에 의존한다.

## 추가적인 범위/적용 문제

- `H'−H`에서 unmatched edge의 부호가 유리하다는 주장은 별도 증명이 필요하다. 삭제된 첫 rank로 끝나는 원래 edge는 shortened tree에 대응하는 matched node가 없으므로, 비교할 때 이를 단순히 “favorable”로 버릴 수 있는지를 명시해야 한다.
- 마지막 raw-threshold 추론은 $B\le KL$ 및 $B'\ge GL'$를 함께 가정하는 조건부 대수다. 실제 raw tree가 주어진 $G$를 만족하는지는 별도 증명해야 한다. 문서가 스스로 경고하듯 welfare 보장만으로 raw tree에 이를 적용할 수 없다.
- 분모에는 $s$가 들어가고 $X=\sum_{i\ge2}a_iY_i/s$이므로 $s\downarrow0$에서 bound가 발산할 수 있다. rank 수가 식에 직접 없다는 사실은 uniform localization을 주지 않는다.
- `B' ≤ B+MδXexp(X)`는 $M'\le M$ 및 $H'−H$ 상계를 사용한다. 이를 위해 단축 seller의 평균 비용이 원래보다 작지 않을 수 있음을 포함해 $M'\le M$의 exact algebraic verification을 적는べきである (第一 mass を再配分する定義と整合する説明が現状不足)。

## 結論

中心の指数和評価は独立には崩せなかった。一方、最初の affine correspondence は cost 0 で明白に成立せず、そこから導く $E$ identity と辺比率の証明に穴がある。現状のまま定理として採用せず、ゼロ質点を含む seller の対応を正確に書き直し、各 $E$ の恒等式・unmatched edge の寄与・$M'\le M$ を別々に検証すべきである。raw threshold への適用は条件付きのままで、一般保証にはならない。
