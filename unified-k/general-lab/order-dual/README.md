# One multiplier and a two-variable state for the self-bound, k=9, j=2

**Status.** Section 2 is a proof that the dual value below bounds the right
side of (3) in [self-bound](../self-bound/README.md). The maxima in section 3
are floating-point and use grids, so they are **not** certified. No case is
excluded by this directory yet.

## 1. Setting

Notation of [self-bound](../self-bound/README.md), with N=k−1−j, m for m′ and
b relaxed to s. Write P_i=Π_{l≤i}(1−a_l), P_N=q, Y_1=1−s, R=Σa_iY_i,
m=1/q−1−R+w, A=1−w/s, U_i=1−P_{i−1}Y_i, z_i=TAU_i/m, and

    F = q Σ a_iY_i [T(1−Y_i+S_i−w) − m + Tw φ_i(t)] / (U_i−w),
    φ_i(t) = (z_i−t)(1/t) j(1−t^{−1/j}).

On the admissible set z_i≥t and U_i−w≥s−w>0, so no positive part is needed
([proof](../self-bound-dp/README.md), section 2.2).

## 2. The bound

Fix the outer point o=(s,w,t,q,m).

**Remove S.** By Y_l≤Y_1 and AM-GM on the first i−1 hazards,

    S_i ≤ σ_i(P_{i−1}) := (1−s)(i−1)(1−P_{i−1}^{1/(i−1)}),   σ_1=0.

S_i enters with coefficient q a_iY_i T/(U_i−w) ≥ 0, so replacing S_i by σ_i
does not lower F. The stage reward r_i(P_{i−1},P_i,Y_i) now depends on the past
only through P_{i−1}.

**Keep m through one multiplier.** R=1/q−1+w−m =: R(o). For every real ν,

    F ≤ Σ_i [ r_i + ν a_iY_i ] − ν R(o).

**Keep the order exactly.** With state (P,C), C the previous profit,

    V_{N+1}(q,C)=0,
    V_i(P,C) = max_{q≤P'≤P, 0≤y≤C} r_i(P,P',y)+ν(1−P'/P)y+V_{i+1}(P',y),

and the first stage uses y=1−s. Hence F ≤ V_1(1,1−s) − νR(o) for every ν.

Multipliers on the averages of Y_i−Y_{i+1} in place of the state C are weaker:
they give about 1.004 at a point where the bound above gives 0.983. Replacing m
by its AM-GM lower bound without ν gives at least 1.035.

**Certificate form.** No optimal V is needed. Take any functions V_i with
V_i(P,C) nondecreasing in C and V_{N+1}(q,C)≥0. If, on the whole region,

    r_i(P,P',y)+ν(1−P'/P)y+V_{i+1}(P',y) − V_i(P,y) ≤ ε_i,

then F ≤ V_1(1,1−s) − νR(o) + Σε_i. The check has three variables per stage.

## 3. Floating maxima over the outer variables

| k | j | max of min_ν dual | where |
|---|---|---:|---|
| 9 | 2 | 0.9855 | s=.058, w→0, t→1, q=.589, m=.259, ν≈1.04 |
| 10 | 2 | 1.0001 | s=.059, w→0, t→1, q=.586, m=.261 |
| 11 | 2 | 1.0107 | s=.062, w→0, t→1, q=.578, m=.273 |

For k=9 two optimiser seeds agree, and 24,602 random outer points gave none
above 0.981 on a coarse grid. Grids restrict the inner maximum, so these values
are slightly low. At the maximiser of F itself (0.97404) the dual is 0.9749.
For k=10 and 11 this version is not enough. The loss is in σ_i when a_1 is
nearly zero and Y_2 is well below Y_1.

## 4. Reproduce

    python3 -B dual.py point            # needs numpy
    python3 -B dual.py search 9 3 45    # k, seed, seconds; needs scipy
