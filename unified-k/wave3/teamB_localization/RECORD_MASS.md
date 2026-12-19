# An inactive first high contact forces majority mass at zero

Under RECORD_CAP's hypotheses (k≥8, inactive first branch,
first cost a weak high record), we have

    q > 53/100,      t=log(1/F₁) < 14/25.

Here q is the actual probability of zero cost, Q=q/F₁,
C=1/F₁ and u=1−Q. Use RECORD_CAP notation throughout.

## Elimination of first leaves

Radial stationarity in INACTIVE_TRANSFER gives

    C(1+H)/Q−H = Σ_nonroot w(K−n_v).

At each suffix nonroot node, the recursion and nonnegative
child scores give K−n_v≤δ/L_v≤δ/R=Kb.
Every other nonroot is a first leaf with parent in J from
INACTIVE_STATIONARY. Its weight is w uℓ/Z, where w is the
parent weight, and K−n_leaf=δ/Z. The exact contribution is

    u δ Σ_J wℓ/Z²
      = (u/R)[K Σ_J wℓ−RC(1+H)/Q²]
      ≤ (u/R)[K e−RC(1+H)/Q²].

The equality is fixed-R stationarity. Move the last term to
the left and use Q+u=1, then H≥Hs and C/Q²>1. Thus

    C/Q²+(C/Q²−1)Hs ≤ Kb Hs + uK e/R.                       (1)

## Rational exclusion

Run python3 -B verify_record_mass.py: PASS 1581.
The initial box follows from RECORD_CAP and INACTIVE_BYPASS.
For the lower endpoint c>1/200 use KQc>KQh≥t²/2 and t>9/40.
A box is outside the target if T<14/25 and
(1−U)(1−T/100)^100>53/100, where T,U are upper endpoints
for t,u. This uses exp(−T)≥(1−T/100)^100.

As in RECORD_CAP, use lower bounds on C,B,R,b,a,Hs (called H
in the code) and an upper bound on e given by t−R Hs
since a≤t. In particular b≥[t+u+(exp(t)−1−t)/c]/(KQ).
The second lower bound on b is from REENTRY_MARGIN.
For the four refinement steps use successively

    b ≤ 1−RC(1+Hs)/(K Q² e),
    a = B−1−R(1+Kb),
    Hs ≥ a/(R+1+a/2−a/t),    e=a−R Hs.

The denominator in the Hs test is positive since a≤t.
At every step retain the stronger lower bound on a. No
convergence is required. The upper bound bh on b is still
valid after the final refinement.

From RC(1+H)≤K Q² e(1−b) and e≤t−R Hs, putting
P=K Q²(1−b) gives Hs≤(Pt/R−C)/(C+P). This increases
with P and t and decreases with R and C, giving Hupper.
Htot=P e/(RC)−1 with outward inputs bounds H itself.
Apply RECORD_CAP's disjoint-group test with Htot using
monotonicity of H/(1+H). Finally test (1) with Hs lower
on the left and Hupper on the right. The script uses 91/20
for upper K and its local q,Q denote endpoints of Q.
All comparisons are rational and unresolved boxes abort.
