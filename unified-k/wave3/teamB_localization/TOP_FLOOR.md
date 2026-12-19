# A positive lower bound on the gain preceding a first strict drop

Under full activation at an attaining seller, k≥8, suppose a strict
positive suffix-record drop occurs. Use TOP_CONTACT to write
Y₁=...=Y_b=x>max_{i>b} Y_i. Then

    3/100 < x Σ_{i≤b} a_i ≤ t < 17/100,

where t is the prefix gain at the **last** strict split. The lower
bound concerns the entire initial plateau, not the first high
cutoff block (a single rank after TOP_CONTACT). The two notions
do not agree when several successive ranks tie.

Use FIRST_GLOBAL notation r=1/x−1, u=a₁, R=r+u, A=Σ a_i,
a=Σ a_i Y_i/x, δ=M/(qx), H total nonroot weight. Let p_i be
the sum of hazards through i, p₀=0, p=p_b and D=r+p.
Assume xp≤3/100.

## First plateau motion

Take every suffix child at a maximizing value at least
U=1−P_b max_{i>b}Y_i>c_b, with P_i=q/F_i. This is possible
by the posting argument of TAIL_MOTION at the first split.
Every child of rank through b is at its affine cutoff, by
strict increase of the prefix as proved in TOP_CONTACT.
All positive gains have active children.

Vary the common x of the first b prices in both directions
at fixed masses and fixed suffix costs. Keep suffix values
fixed. Their incoming edges remain feasible at reserves
≥U, since all prices and acceptance levels there are unchanged.
For prefix ranks the affine cutoffs apply at every parent:
at v≤1 the bid at c_b strictly dominates all suffix bids
whenever a suffix bid could trade and c_b is feasible.
Thus use the full ordered recursion on prefix children.
The strict gap protects this comparison for both motions.
Within the prefix, ties at the high parent stay ties. At
lower parents earlier positive bid profits strictly dominate
later ones whenever both are feasible at their costs.

The frozen high sum touches its maximum, so

    Σ_{i≤b} a_i J_i = 0.                                    (1)

Here J_i is PROJECTION_AND_VARIATION (5), counting the root
and all nonroots of incoming rank >i as parents for i. For
clarity, each parent of weight w contributes w times

    1_nonroot (K−n(v)) + n(t_i(v))
         − (v−c_i)n'(t_i(v))/(1−a_i)

and J_i also contains H. Indeed holding the parent fixed,
the derivative of gain f_i(v−c_i) is q a_i and the cutoff
velocity is −P_{i−1}. The mean derivative −q Σ_{i≤b}a_i
contributes H to each coefficient after unfolding. Derivatives
from moving parents are included in the incoming cutoff slope.
At v=c_i use the signed extension of its zero gain from the
right. This equality can occur only inside the moving prefix,
and persists there, so the total derivative of the extended
zero term is zero. The root child at c_{i−1} likewise uses
the right slope, consistent with this convention. No suffix
slope is taken.

## A strengthened early test

Assume Dp≤r(1−p). The prefix-only estimates of HYBRID (Early)
and PREFIX_INTEGRAL apply through c_b: they require only the
diagonal formulas up to that cost, the actual mean, activation
and positive slopes. In particular

    K−n(v) ≥ (δ−Kp²/2)/D   for s=1−x≤v≤c_b,
    x P_{i−1} n'(t_i(v)) ≥ δ/(r+p_i)²   for v≥c_i.

The first follows by the increasing quotient bound of HYBRID.
For the second use PREFIX_INTEGRAL at c_i from the left,
then segment concavity. At the high root the stronger bound
δ/(r+p_{i−1})² holds by the endpoint jump in HYBRID and
δ<Kr. These estimates do not involve later hazards.

Use radial stationarity H+Σ_nonroot w(K−n)=(1+H)/q
from INACTIVE_TRANSFER (2), whose affine motion works also
with active first edges. Subtract the deficits of excluded
nonroots (incoming rank ≤i) and those of included children,
the latter with their parent weights. The total subtracted
coefficient is 1+H. Bound the number in weight of included
parents by 1+H. The nonroot slope term has multiplier
(v−c_i)/(1−c_i). Its weighted sum is at least (a−DH)₊:
all nonroots above c_b are included and

    (v−c_i)₊/(1−c_i) ≥ (v/x−D)₊,

since c_i/x≤r+p and 1−c_i≤x. Flow gives Σ_nonroot wv=xa.
For the root slopes the left rectangles for 1/(r+z)²
over [0,p] exceed the integral by at least u²/(r²R)
from the first interval alone. Hence (1) implies

    δ/(rD) + δu²/(r²Rp) + δ(a−DH)₊/D²
       ≤ (1+H)[1/q+K−(δ−Kp²/2)/D].                         (2)

## Verification

Replace p by P=3(1+r)/100. This weakens (2): the left
decreases and the right increases. The test Dp≤r(1−p)
is checked at P before using (2). If u>P discard immediately.

Use FIRST_GLOBAL through its first-hazard stationarity and
radial bounds, without its final individual J₁ sign test.
The gain estimates use Y_i≤x. Its suffix identities after
removing first leaves use only weak first dominance. A parent
equal to c₁ is counted in that suffix with ℓ=0. All first
leaves with positive gain are at the rank-one cutoff because
the first price wins even at ties. In the fixed-R variation
all higher prices and arguments transform affinely, retaining
such ties, exactly as in SPLIT_LEAF. Thus the strict first
record hypothesis of FIRST_GLOBAL is unnecessary for these
steps. Only its separate variation raising c₁ alone would
need a strict first record.

The checker retains the interval protocol and initial box
of verify_first_global.cpp. It further lower bounds δ by

    r²[K/R − (1+H)/(q(1−u)(1+e))]

from FIRST_GLOBAL (3), since z≥r there. Use lower K, upper
1/q and lower e in this bound. The final comparison uses
lower δ,a and upper 1/q,K in (2), with all remaining
operations outward enclosed. A box failing the prefix length
test is subdivided, never counted as passing.

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_top_floor.cpp
-o /tmp/top_floor and then /tmp/top_floor. Observed PASS 11001893
including internal boxes. Replacing lo and hi with nextafter
towards negative and positive infinity respectively gives
the same count. Both retain the logR padding from HYBRID_BOX.
The upper bound on t is SPLIT_JOINT.
