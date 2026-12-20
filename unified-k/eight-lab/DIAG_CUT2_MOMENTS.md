# A bound for the two-generation correction using two sums

Work at the milestone odds K=204903/45097 on the open diagonal cube.
Use the D_i, Z_j, W_i and L_j of SLACK, and let f_j denote the
original seller mass. For i≥j+2 put B_ij=f_j(U_i−c_j)/q and
u_ij=t_j(U_i). Write E_ij=E(u_ij)/q=Z_j−B_ij. For l<j let
C_ijl=f_l(u_ij−c_l)/q. Then the term indexed by (i,j) in cut2 is
N_ij/E_ij, where

    N_ij = q W_i B_ij/D_i ·
           [L_{j−1} B_ij/Z_j + Σ_{l<j} L_{l−1} C_ijl²/Z_l²].

Each E_ij and N_ij is positive. This formula retains the normalization
used by Profile and Evaluation in slack_check.py.

## A lower bound with an adjustable rational coefficient

Choose positive rational weights w_ij and write

    A = Σ N_ij w_ij,     B = Σ N_ij E_ij w_ij²,     R = 1−F.

For any rational β,

    R + cut2 − (R + 2βA − β²B)
       = Σ N_ij (1−βw_ij E_ij)²/E_ij ≥ 0.

The optimal value of the quadratic lower bound at a point is R+A²/B.
The weight choice w_ij=1/E_ij at a fixed rational reference point makes
the bound exact there at β=1. Allowing β to vary across boxes gives a
certificate candidate beyond the fixed tangent. For a proof on a
particular box we can choose β once, using a rational approximation to
A/B at the box center. The exact sign test then uses R+2βA−β²B over
the whole box. Setting β=0 recovers the forced bound.

The denominators in A and B consist of D_i Z_j² and D_i Z_j Z_l².
The factors D_i, Z_j=D_{j+1} and Z_l=D_{l+1} are distinct for the
indices above. Thus the same denominator product as the minimally
cleared der1 expression suffices when β is fixed:

    (Π_{i=1}^7 D_i)(D_2 D_3 D_4 D_5 D_6).

Use Λ_j=q L_j to remove q from the denominator of L_j, and a positive
integer multiple to clear the rational odds and the chosen weights.
In B the factor E_ij multiplies the numerator. It does not add a
denominator. The degree can still increase through that numerator.
For adaptive β a direct rational test uses B R+A², which can require
larger products. The fixed-β form can be checked with outward
arithmetic on each subbox, with the same validity inequality.

## Exact replay of candidate points

Run `python3 -B diag_cut2_moments.py`. The weights come from A2
CENTER. The script independently assembles every N_ij/E_ij from
the cost/cutoff recursion and checks their sum against cut2.
It checks the fixed and optimized lower bounds at CENTER and at
the 115 rational points in the recorded margin search. These are
pointwise tests and an algebraic reduction. The next section
records a separate whole-box sign check.

## Certified box around the mixed-direction probe

The same script now also checks the closed box of radius 1/750
around the rational probe of DIAG_BRIDGE §2.2, whose center has a
negative forced residual. The entire box is at distance greater
than 19/1000 from A2 CENTER in the sup norm.

Fix β=907221/896638, selected from A/B at the probe. The exact
recurrence and the factored expression give the same value there.
For the box sign, evaluate the factored expression and its
derivatives by dyadic interval AD. Subtract r times the sum of the
absolute midpoint gradient bounds and r²/2 times the sum of the
absolute full-box Hessian bounds. By Taylor's theorem this gives
a lower bound throughout the box. The replay gives a floor of 446798985/10^12 for this bound. The reciprocal-free factor uses only the D and Z
divisions described above. This is an additional exterior box at the
milestone and leaves the rest of the exterior to be covered.
