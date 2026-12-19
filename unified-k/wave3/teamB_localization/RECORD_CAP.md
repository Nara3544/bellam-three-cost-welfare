# Inactive weak record implies c₁ < 9/50

Use INACTIVE_STATIONARY (thus l=1), with high value one.
Write t=log C, c=c₁, b=h/c, Q=1−u, R=cQ/(1−c),
B=C/(1−c), δ=B−1−R−a, where a=z/(1−c)=Σ_{i>1}a_i y_i.
Here a_i=f_i/F_i and y_i=F_i(1−c_i)/(F₁(1−c))≤1.
We have a≤Σ_{i>1}a_i≤t, B≤(K+1)a, δ=KRb.
By REENTRY_MARGIN, R(1−b)<17u/20. By INACTIVE_BYPASS,
u<13/50. The bounds 9/40<t<11/10 and c<3/5 follow
from INACTIVE_STATIONARY, INACTIVE_MASS and LIVE_BLOCK.

Delete rank-one leaves from the frozen tree and write Hs for
the remaining nonroot weight, e=Σ wℓ over these nodes, with
ℓ=(v−c)/(1−c). The normalized denominator L=E(v)/(qx)
is R+ℓ+Σ_{i>1}g_i. Every positive suffix gain has a retained
child since c is an allowed reserve for missing it and h<c.
Cancelling those flows yields R Hs+e=a. At a root child i,
L≤R+1+Σ_{1<j<i}a_j y_j−y_i by the winning-price argument
in INACTIVE_MASS divided by 1−c. Cauchy on the first level
using Σ a_i y_i²≥a²/t gives

    H≥Hs≥a/(R+1+a/2−a/t).

The ratio is increasing in a. Equation (2) in INACTIVE_BYPASS
with Z≤R gives RC(1+Hs)≤K Q² e(1−b). Keeping H in
the disjoint-group estimate there yields

    4(1+b)u C(1+H) ≤ K Q²(1−b)² H.

Finally the exact sum over normalized nonroot denominators gives

    B/K+(δ/K)H = Σ w L ≤ t+t²/4+u e.

Indeed the removed leaves contribute at most u e (the root
first leaf is absent). For the remaining sum use the gain
bound of FIRST_GLOBAL, section "Gain bound allowing arbitrary
cutoffs", on suffix ranks alone. In its notation replace r by
R, 1−h by ℓ, and the initial acceptance by F₁. The normalized
suffix gains are a_i(y_i−(1−ℓ)F_i/F₁)₊, the denominator is
exactly L above, and at the first level 1−ℓ≥F₁ y_i/F_{i−1}
by comparison with bid c_i. Thus the modified recursion with
unit source gives at most 1+p at each node of preceding hazard
sum p, and the first-level weighted bound is
y_i(1+[p(1−y_i)+p²/2]/[R+p+1−y_i])≤1+p/2.
The ratio is ≤1 since p≤t<11/10 and p²/2<1.
Summation with weights a_i gives the stated bound.

Run python3 -B verify_record_cap.py: PASS 329. The checker
covers t,c,u with c≥9/50. It uses the degree-nine exponential
lower bound, δ=[C−1−t+c(t+u)]/(1−c)+(t−a),
and δ/K>R−17u/20. The variable delta bounds δ/K below,
not δ. For Hs use a≥B/(1+κ) and the upper R,t endpoints.
The resulting e upper and H upper enter the two stationary
tests. The width guard aborts on any unresolved box.
