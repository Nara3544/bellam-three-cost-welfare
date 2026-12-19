# Strict diagonal slopes uniformly in the number of costs

**Claim.** For any finite active diagonal (Ks≥d), 0<K≤κ=91/20,
every raw left endpoint slope in ENDPOINT.md is positive. In particular
the bypass exclusion there and in LOCAL_BARRIER.md applies around
every minimizing diagonal for k≥8 by benchmark decrease and the
rational k=8 upper witness (odds <4.55). The ordered transverse
derivatives are a separate question.

Use notation of ../../prover/DIAGONAL_TELESCOPING.md §3. Put x=1−s,
r=s/x, δ=d/x. Induct on the segments. On the first n=K−d/v.
On the earlier segments assume strict increase and the upper bound
(14), which follows after each successful step by its original proof
using only monotonicity. Also n≥K−d/D by positivity of child terms,
where D=E/q. At endpoint v=c_i, 2≤i≤k−2, put A=Σ_{l≤i}a_l.
For j<i write p=P_{j−1}, a=a_j, b₀=Σ_{l<j}a_l,
h=P_i/P_j and V=r+b₀+ah. Then D(v)=x(r+A),
D(t_j(v))=xV, G_{ij}=x(1−h). At this child (14) gives

    p n'(t_j) ≤ [K(1−p)+pδ/V]/(xV).

In the differentiated identity before (15), the covariance is
nonnegative. The negative term divided by d is therefore at most

    Σ_{j<i} a(1−h) (r+A) a [K b₀/(δ V)+1/V²],             (1)

using H_{ij}≤1 and 1−p≤b₀. Pick j maximizing the factor after
a(1−h). Since 1−h≤Σ_{j<l≤i}a_l, the sum of weights is at most
(A²−Σ a_l²)/2 ≤ (A²−a²)/2. For this selected index define

    B=b₀+a−log h ≥ A,   t=a/B,   u=b₀/B,   h=exp(−B(1−t−u)),
    C=exp(B(1−t))/(1−Bt)−1 ≤ 1/P_i−1.

The logarithm in B is essential. Truncating the positive sum for d
at i gives δ≥(1+r)C−B. As C≥exp(B)−1>B, activation δ≤Kr
implies C<K≤κ and B<9/5 (the degree-four Taylor lower bound at
9/5 already exceeds 1+κ). Put R=(C−B)/(B²(κ−C)).
Then r≥B²R and δ≥κ B²R. Replace K/δ by 1/(B²R).
Both (r+B)/V and (r+B)/V² decrease weakly in r because b₀+ah≤B.
Consequently (1) is bounded above by

    (1−t²)t B² (1+BR) [1/(BR+u+th)² + u/(R(BR+u+th))]/2.   (2)

## Rational certification of (2) < 1

Run python3 -B verify_uniform.py. It recursively covers B∈[0,9/5],
t,u∈[0,1] by closed boxes, splitting the longest side. No unresolved
box is accepted. Here are the bounds used on each box.

* The coefficients of B^n in C for n≥1 are
  Σ_{j=0}^n t^j(1−t)^(n−j)/(n−j)!. They increase weakly in t
  since the derivative of 1+C in t is B²t exp(B(1−t))/(1−Bt)²
  with nonnegative coefficients. Truncation at n=8 at lower endpoints
  gives lower bounds e for (C−B)/B² and c for C, hence r_code=e/(κ−c)
  for R. Boxes outside t+u≤1, Bt<1 or C<κ are discarded.
* The degree-nine Taylor polynomial of exp(−l) at the upper bound
  l=B_hi(1−t_lo−u_lo) gives a positive lower bound for h (positivity
  on [0,9/5] also follows from the degree-three lower bound at 9/5
  plus the degree-four and five terms, or the explicit guard in code).
* With w=u+th≤1, (1+y)/(y+w)^j decreases for y≥0, j=1,2.
  Use lower endpoints in y=BR and w, upper endpoints for positive
  outside factors, and 1−t_lo² for 1−t². This is the final test.
  Near B=t=u=0 use instead t/(BR+u+th)²≤1/(4BRh)
  and u/(BR+u+th)≤1. Bound (1+BR)/R by 1/r_code+B_hi.
  All tests are strict rational comparisons.

This proves positive endpoint slope, closing the induction via ENDPOINT.md.

## Ordered strip, with no proximity requirement on hazards

Let ε=1/200. For an ordered active seller with x=Y₁, Y_m≥(1−ε)x
and Σ a_l>1/(κ+1), the same strict slope conclusion holds.
The sum condition is automatic for a normalized strict high violation
with passing low test since 1<S≤(K+1)Σ fᵢ(1−cᵢ)≤(κ+1)Σ aᵢ.

In this extension use A=Σ_{l≤m}a_l, and at each endpoint v≤c_i
put h=P_m/P_j for the selected j (and likewise in every summand).
Now B=b₀+a−log h≥A. The estimate on δ remains valid because
Y_l≤x and we use the whole sum. At v=c_i or the last endpoint U_m,

    (1−v)/P_j ≥ (1−ε)xh,
    G_{ij} ≤ x(1−h+ε),     D(v) ≤ x(r+A+ε),
    D(t_j(v)) = 1−Y_j + Σ_{l<j} a_lY_l + a_j(1−v)/P_j
               ≥ x[r+(1−ε)(b₀+ah)].

The displayed equality uses that t_j lies in the preceding cost
interval. Thus in (1) use weights a(1−h+ε), factor r+A+ε and
V=r+(1−ε)(b₀+ah). The weight sum is at most
(B²−a²)/2+εB. This changes (2) by replacing 1−t² by
1−t²+2ε/B, 1+BR by 1+BR+ε/B and u+th by (1−ε)(u+th).
The second verification run uses precisely these replacements, always
rounding ε/B upwards and subdividing when B_lo=0 unless excluded.
The decreasing-ratio argument still applies. The two runs visit
3565 and 5877 boxes respectively, including internal boxes.

In particular on this strip the ordered canonical high score equals
the raw one. This does not settle the sign of its transverse derivatives.
