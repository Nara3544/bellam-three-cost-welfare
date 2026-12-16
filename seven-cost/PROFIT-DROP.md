# Seven costs: no ordered high-profit ratio at most 5/8

The proof detects a drop after **any** of the five interior positive costs. It applies to the true active canonical test at $0<K\le K_*=462573/100000$ with ordered positive-cost high profits; no clipping or equality claim is needed for a looser surrogate.

Use [the ordered notation](../six-cost/ORDERED.md) with six positive costs. Assume $Y_{j+1}\le \rho Y_j$, $\rho=5/8$, and write $n=6-j$. Split the first $j$ positive costs (the prefix) from the last $n$ (the tail). Put
$$
 a=\sum_{i\le j}a_i,\quad b=\sum_{i>j}a_i,\quad
 S=\sum_{i\le j}W_i=a(1-t),\quad V=\rho b(1-t),\quad V'=\sum_{i>j}W_i.
$$
Then $0<s\le t<1$, $V'\le V$ by monotone profits, and
$$
 1/P_j\ge A=(1-a/j)^{-j},\qquad
 P_j/q\ge B=(1-b/n)^{-n},\qquad
 d=q^{-1}-1-S-V'\ge d_0=AB-1-S-V .
$$
The first two comparisons are AM–GM. In particular $d_0\ge0$, and $d_0<K_*t$ by activation. Set
$$
 L=\sum_{i\le j}W_i/D_i\ge L_0=j[(1+S/t)^{1/j}-1]
$$
by the logarithmic integral and AM–GM in [SMALL-SWITCH.md](SMALL-SWITCH.md), applied to the first $j$ costs only. The argument for that inequality requires no small-switch hypothesis.

## 1. Conditioning with a mean adjustment

Condition the seller on its first $j+1$ costs, including zero. Its mass at zero is $P_j$; gains divided by zero mass through $c_j$ are identical to the original normalized gains. The mean divided by zero mass is $d_p=P_j^{-1}-1-S$. Thus
$$
 d-d_p=q^{-1}-P_j^{-1}-V'\ge A(B-1)-V=Z-V\ge0
$$
since $B\ge1+b$. At every original active threshold $U_i$ for $i\le j$, the new normalized canonical prefix at $K_p=K_*+\delta$, $\delta=11/100$, is at least the original value plus $\delta+(Z-V)/D_i$. Indeed for buyer values through $c_j$ the deleted bids cannot be profitable and all positive profits have the same conditional rescaling. Induction on cost steps implies the conditional canonical values dominate the original ones there. Now the conditional raw test at each $0<v\le U_i$ adds at least $\delta+(d-d_p)/(E(v)/q)$ to its original counterpart. Take the running supremum and use original activation to remove the outer zero. This proof does not require a maximum to be attained. For the high buyer, the retained thresholds through rank $j$ are unchanged: the ordered profits ensure the next missed-cost boundary compares the reserve itself to each rank's own bid. Equal-profit ties use the first maximizing bid.

The [six-cost theorem](../six-cost/README.md) applies since $K_p=4.73573<4.739$; the conditioned high score is at most 1 and the full prefix is at most $K+1$ through the top cost. Consequently the full score $J$ obeys
$$
 J/q\le 1/P_j-\delta S-(Z-V)L_0+(K_*+1)V .
$$
As $q^{-1}-P_j^{-1}\ge Z$, it suffices that
$$
 \delta S+Z+(Z-V)L_0\ge(K_*+1)V.                                   \tag{1}
$$
This bound is especially useful for tails with vanishingly small seller mass.

## 2. Two elementary prefix majorants

Always $J/q\le(K_*+1)(S+V)$. The same capped raw comparison as in SMALL-SWITCH gives
$$
 J/q\le K_*S+(K_*+1)(V+H)-d_0 L_0,\qquad
 H=\sum_{i\le j}W_i G_i/D_i .
$$
First, $G_i/D_i\le a_{<i}=\sum_{\ell<i}a_\ell$. If $a_{<i}\ge1$ this is immediate. Otherwise $X_i=\sum_{\ell<i}W_\ell\le a_{<i}$ and $1-P_{i-1}\ge1-\exp(-a_{<i})\ge a_{<i}(1-a_{<i})$. Therefore $(1-a_{<i})X_i\le a_{<i}t_i+(1-P_{i-1})Y_i$, proving the comparison. By opposite covariance with decreasing $Y_i$, the mean of $a_{<i}$ under weights $W_i$ is at most the mean under $a_i$, itself at most $(j-1)a/(2j)$. Hence $H\le S(j-1)a/(2j)$.

Second, putting $x=(j-1)S/(2j)$, the Jensen argument of SMALL-SWITCH with the negative term dropped and $1/(1-s)\le1/(1-t)$ yields
$$
 H\le \frac S{1-t}\left(\frac25 x+\frac35\frac{tx}{t+x}\right).
$$

## 3. Replay

[verify_profit_drop.py](verify_profit_drop.py) covers $[0,j]\times[0,n]\times[0,1]$ in $(a,b,t)$ by subboxes. In each it verifies either the activation exclusion $d_0>K_*t$, (1), or one of the three score bounds above against $1/q\ge AB$. It uses only Python integers and one-sided arithmetic on the $2^{-32}$ grid. Lower $A,B,Z$ use the lower $a,b$ endpoints. The function $d_0$ increases in all three coordinates because $A',B'\ge1$; its lower bound subtracts an extra grid unit for a floor. Lower $L_0$ uses upper $t$, lower $S$ and 24 bisections of a positive root, accepting a lower endpoint only when verified by integer powers. For $Z-V$ use the maximum of zero and the computed lower bound. The upper endpoint $t=1$ is never used in a division by $1-t$. Both children of all splits are required to pass.

Run under Python 3.10+ with assertions enabled. For $j=1,\dots,5$ the certified leaf counts are respectively 1,483; 2,941; 8,479; 11,543; 11,020. The maximum depths are 26, 24, 25, 26, 26. This proves the exclusion independently of any global ordered localization or seven-cost minimizer.
