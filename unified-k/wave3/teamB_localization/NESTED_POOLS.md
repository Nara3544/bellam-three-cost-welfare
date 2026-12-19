# Nested parent pools for two inactive ranks

Use SPLIT_BUDGET. Write x=X/H and t=X₁/H. A child entered
at rank one has value at most c, so it cannot have any positive
outgoing gain. Thus the first parent pool weighs at most H−X₁.
The rank-two pool weighs at most H−X as before. With upper
bounds A≥Qc and B≥b−μ the two concavity estimates give

    D*/H ≤ A t(1−t) + B (x−t)(1−x)/(1−t).

Here 0≤t≤x<1. For fixed t/x the right side divided by x is
nonincreasing in x, since (1−x)/(1−(t/x)x) is nonincreasing.
Hence one may replace x by its positive lower bound α and t
by αt/x. Renaming the latter variable s and setting R=B(1−α)²,
the resulting numerator is

    Bα(1−α) + (A−R)s − A s² − R s²/(1−s)
    ≤ Bα(1−α) + (A−R)₊²/[4(A+R)].

The last step maximizes a quadratic on the nonnegative line.
Divide by α and subtract a lower bound on Qh for the unit
score test of CHARGED_CEILING. The checker uses point upper
bounds A,B before computing R and encloses all subsequent
operations. This avoids assuming monotonicity of the quadratic
relaxation in either cap.

## Recovering the mean from the available weight

For any inactive length l, PARENT_FLOW and SPLIT_BUDGET give

    (1−Q)(c+Y/H)−μ ≤ D*/H ≤ (b−μ)x(1−x/l).

An upper bound H₊ gives x≤r=min(1,1−W_lower/H₊).
Reject r≤0. For l≥2 the quadratic is increasing up to 1.
Put m=r(1−r/l)<1. Then

    μ ≥ [(1−Q)(c+Y/H)−bm]/(1−m).

This uses an upper bound on the quadratic before rearranging,
so no monotonicity of the final ratio is assumed. For l=1
one may instead take m=1/4. In verify_five_mass.cpp use
l=2 and CONTACT_MEAN's lower Y/H with the charged ceiling.
The lower μ is also checked against (1−Q)b.

## Verification

For the first band run in this directory

    sed 's/.8125,.828125/.8125,.8203125/' verify_five_mass.cpp > /tmp/mass105.cpp
    clang++ -std=c++17 -O3 -ffp-contract=off /tmp/mass105.cpp -o /tmp/mass105
    /tmp/mass105

PASS 5925551 covers 13/16≤Q≤105/128. With SPLIT_BUDGET
this forces Q>105/128 in the eight-cost inactive case.
The unmodified main targets the wider interval ending at 53/64.
The ceiling and nested variants isolate the successive changes.
