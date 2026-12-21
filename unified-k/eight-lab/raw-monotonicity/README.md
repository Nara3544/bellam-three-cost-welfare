# Activated staircase monotonicity up to comparison odds 249/50

**Scope and novelty.** At baseline [`966b7b1`](https://github.com/Nara3544/bellam-three-cost-welfare/tree/966b7b1ff457a50235b5e0ed1ea742105c612660), [UNIFORM.md](../../wave3/teamB_localization/UNIFORM.md), together with its [endpoint implication](../../wave3/teamB_localization/ENDPOINT.md), already gives strict raw monotonicity for all finite equal-profit supports at `K ≤ 91/20 = 4.55`. The result below extends the verified upper comparison odds to **`249/50 = 4.98` for at most eight seller costs**, counting the cost at zero. In particular, the replay for twelve costs at the smaller odds `204903/45097` is an independent check, not an extension of that older result. The older result already covers the 81.9612% milestone.

**Proposition.** For the equal-profit staircase family with `2 ≤ k ≤ 8` seller costs, `0 < K ≤ 249/50`, and closed activation `D ≤ r` as defined below, the normalized raw prefix is strictly increasing from the first to the last high-buyer cutoff (a singleton when `k=2`). Thus the true running-maximum canonical recursion for the adverse-tie model agrees with the raw one on that interval, and the high-buyer identity `1-S=B-KL` is exact, by [DIAGONAL_TELESCOPING, Theorem 2](../../prover/DIAGONAL_TELESCOPING.md#2-exact-algebraic-telescoping-theorem-all-k-ge-2). No optimizing-pair, stationary-point, or localized hazard-box hypothesis is imposed. No value of the unrestricted eight-cost welfare guarantee, no new diagonal lower bound at the milestone, and no claim for unequal profits follow. 

The three-variable cover below also independently certifies `2 ≤ k ≤ 12` for `0<K≤204903/45097`. Do not extrapolate the new larger odds to larger supports without a corresponding proof. Comparison odds are parameters of a bound, not a statement that the guarantee equals `249/299`.

## 1. Recursion and derivative

Use the notation of [LAST-SPLIT §2](../../../continuous/rate/LAST-SPLIT.md#2-a-two-sided-slope-estimate-without-a-running-maximum). The seller has zero as its first cost, followed by m=k−1 positive hazards a_j∈(0,1) and radial coordinate r>0. The indices j of the hazards start at one. Set P_i=∏_{j≤i}(1−a_j), p_i=Σ_{j≤i}a_j, q=P_m, A=p_m, and D=((1+r)(1/q−1)−A)/K. Activation is D≤r; always D>0, since 1/q≥exp(A)>1+A.

For coordinate b=p_i+t with 0≤t≤a_{i+1}, put Q=r+b, h_j=a_j P_i/P_j, s_j=h_j(1−t), g_j=a_j−s_j, b_j=p_j−g_j=p_{j−1}+s_j, and Q_j=r+b_j. The normalized raw prefix n (divide raw by K) satisfies

    Q n(b)=Q−D+Σ_{j≤i}g_j n(b_j).

This coordinate is increasing in physical value v=1−xP_i(1−t), x=1/(1+r). Child b_j lies in step j−1, in its interior when the parent is in its open step. On internal step boundaries the term with newly active j=i vanishes, and earlier formulas match, so n is continuous. Through the endpoint p_{m−1} all these statements use a finite piecewise rational recursion; for m=1 the endpoint interval is a singleton. Positivity of the denominators and D≤r imply n≥0 inductively, and the recursion also gives n(b)≥1−D/(r+b).

Maintain the two bounds on each open step i:

    0 < n'(b) ≤ [1−P_i n(b)]/(r+b).                      (1)

The base is n=1−D/(r+b). Write n_j=n(b_j) and n'_j=n'(b_j). Direct differentiation gives

    Q² n' = D + Σ_j (h_j Q−g_j)n_j − Q Σ_j h_j g_j n'_j. (2)

To sign the middle sum, add index 0 with h_0=P_i, g_0=r+1−P_i(1−t), n_0=0. Then Σ h_j=1, Σ g_j=Q, and g_j/h_j=P_j/P_i−(1−t) for j≥1; g_0/h_0=(1+r)/P_i−(1−t) is largest. Thus g_j/h_j decreases with j, while n_j is nondecreasing by induction and the ordered child intervals. Pairing terms yields Σ_{j<l}h_j h_l (g_l/h_l−g_j/h_j)(n_j−n_l)≥0. The index 0 adds zero on the left.

From (1) at the earlier child and n_j≥1−D/Q_j, obtain

    n'_j ≤ (1−P_{j−1})/Q_j + D/Q_j² ≤ p_{j−1}/Q_j + D/Q_j².

Therefore positivity in (1) follows if

    Q Σ_j h_j g_j [1/Q_j² + p_{j−1}/(D Q_j)] < 1.        (3)

Once the derivative is positive, the upper bound in (1) follows directly from the differentiated recursion: Q n'=1−n+Σ_j h_j n_j−Σ_j h_j g_j n'_j ≤1−n+(1−P_i)n, since n_j≤n(b) by monotonicity and continuity and all n'_j>0. Hence only (3) remains.

## 2. Small A (no boxes)

For A≤1/5 and comparison odds K≤5, use 1/q−1−A≥A²/2 to get r≥A²/10, D≥A²/10 and D≥r A/5. For each summand set a=a_j, p=p_j, u=p−a. The product inequality gives g_j=a[1−(P_i/P_j)(1−t)]≤a(b−p)≤a(A−p). Also h_j≤a and Q_j=r+p−g_j≥r+(1−A)p. Thus write the left of (3) as at most

    A (r+A) (Σ_j a_j) max_j [a/(r+(1−A)p)² + a u/(D(r+(1−A)p))]
    ≤ A²(r+A) max_j [a/(r+(1−A)p)² + a u/(D(r+(1−A)p))].

Here we have used g_j≤aA and Σ_j a_j≤A. For the first part, a≤p implies a/(r+(1−A)p)²≤1/[4r(1−A)]. For the second part, a u≤p²/4 and p≤A imply a u/(r+(1−A)p)≤ A/[4(1−A)]. Altogether the two parts are bounded respectively by

    (A²+10A)/[4(1−A)],
    (5A²+10A²)/[4(1−A)].

The sum is (16A²+10A)/[4(1−A)] ≤ 33/40 < 1. The second bound uses (r+A)/D≤5/A+10/A=15/A.

## 3. Remaining A and a three-variable exact cover

Suppose the true support uses m≤M hazards, where M is the checker input. Activation gives 1/q<K+1 since (1/q−1−A)>0; therefore A<2: for A≥2 the degree-four exponential sum at 2 already equals 7, above 1+5, and the true exponential is still larger.

At each fixed parent, h_j≤a_j and g_j≤a_j(b−p_j). Thus (3)'s left is at most the total coefficient Σ_{j≤i} a_j(b−p_j) multiplied by the maximum of Q a_j[1/Q_j² + p_{j−1}/(D Q_j)] over those indices. For any given index attaining the maximum set a=a_j, p=p_j, u=p−a. Since b≤A and b−p_j≤A−p_j,

    Σ_{j≤i} a_j(b−p_j) ≤ (A²−Σ_all a_j²)/2
                          ≤ (A²−a²−(A−a)²/(M−1))/2 =: J.

Indeed the full sum with A−p_j equals the sum of all pair products (order is immaterial). Cauchy–Schwarz for the other hazards (pad zeros to M−1 slots) proves the second inequality. The zero-child case of the step has no terms and needs no cover.

Activation gives the following lower bound for r:

    r ≥ (1/q−1−A)/(K +1−1/q).

Denote the right-hand side by r_act. Since D=((1+r)(1/q−1)−A)/K is increasing in r and equals r_act when r=r_act, both r and D are at least r_act. An underestimate of r_act can therefore replace both. Conditional AM–GM on the other hazards gives

    1/q ≥ [ (1−a) (1−(A−a)/(M−1))^(M−1) ]^(-1).

The box uses P = the minimum of this over its relaxed interval, freezing A at A0 and clipping (A0−a) to zero if negative. The minimum occurs by clamping a=A0/M to [a0,a1]; below A0 the logarithmic derivative changes sign there, and above A0 the bound is 1/(1−a), increasing. Thus P≤1/q universally in each box with A≥A0, a∈[a0,a1]. When P≥K0+1 the box is infeasible. Otherwise set L=(P−1−A1)/(K0+1−P). For actual A≤A1, K≤K0, the activation expression is at least L whenever L>0; similarly D≥L.

The child offset satisfies b_j≥u and b_j≥p−a(A−p). Once the infeasibility check p0=a0+u0<A1 passes, the code uses b_lo=max(u0,p0−a1(A1−p0)). This is a lower bound throughout each feasible box and b_lo≤p0<A1. Here L>0 is required before using any denominators. For any fixed 0≤b_lo≤A1, (r+A1)/(r+b_lo) and (r+A1)/(r+b_lo)² are nonincreasing in r>0. Consequently the maximum's contribution is bounded by

    U = (L+A1) a1 J_hi [1/(L+b_lo)² + u1/(L(L+b_lo))],

where J_hi=[A1²−a0²−max(0,A0−a1)²/(M−1)]⁺/2. All quantities in this final bound are rational. Cover [1/5,2]×[0,1]×[0,2] for (A,a,u); discard p0≥A1 (all true active indices have p<A since b≤p_{m−1}<A), a1=0, a0≥1, or P≥K0+1. Each remaining box must prove U below the specified rational threshold, which is strictly less than one, or be cut into both closed halves. The certificate recomputes every test without floats. Depth limit failures exit nonzero. The bound includes seams, small hazards and activation equality; all inequalities are for the open physical domain, not a claim at invalid denominators q=0 or r=0.

## Reproduction

Run these commands with Python 3.12 (standard library only).

    python3 -B verify_raw_monotonicity.py
    python3 -B verify_raw_monotonicity.py 7 249/50 9999/10000
    python3 -B verify_raw_monotonicity.py 11 204903/45097 99/100

The first run is a shorter eight-cost check at `K≤24/5`. The arguments are the maximum number of positive hazards, the upper comparison odds, and the strict acceptance threshold. A bounding run tests the full cover for the selected triple, not just the parameter endpoint. For a second implementation with a different split policy and rational cross multiplication, run `python3 -B audit_raw_cover.py`. See [AUDIT.md](AUDIT.md) for observed counts, seam checks, and the scope of the independent review.
