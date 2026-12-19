# Retaining the normalized profit factor in the live gain

Under PREFIX_FLOW use the same granular hazard cap a, normalized
profit y_i in (0,1], incoming weight z_i=A a_i y_i, and d_i=1−y_i.
Here a_i denotes the actual hazard and p_i its preceding sum.
The linear excess term in THREE_GAIN is bounded above by

    Σ z_i p_i d_i/(R+p_i+d_i) ≤ z a Δ/[A a(R+a)+Δ].

Indeed replace each p_i by a by monotonicity. The remaining
function d↦ad/(R+a+d) is increasing and concave. Under weights
z_i/z the average d is at most Δ/(Aa), since

    Σ a_i y_i² ≥ (Σ a_i y_i)²/a = (z/A)²/a.

This proves the claim by Jensen, including Δ=0. The cubic term
from PREFIX_FLOW is unchanged. No premise about the first price
or the length of the inactive block enters this improvement.

## Joint bound

Set r=1+R/a, D=Δ/(Aa), P=A(n−1)a²/(2nz). Then the same
sum is also at most z DP/(rP+D). Indeed R+p_i≥r p_i,
and the function pd/(rp+d) extended by zero on the axes is
increasing in both coordinates and jointly concave. This is
the perspective of the concave function x/(r+x). The weighted
mean of p_i is at most P by z_i≤A a_i and the pair-product
bound Σ a_i p_i≤(n−1)a²/(2n). Use the previous mean bound
on d_i and apply joint Jensen. These two bounds hold for
any live count. At n=4 the code bounds P using the positive
lower endpoint max(z_lower,C_lower/L_upper).

## Four live ranks

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_four_jensen.cpp
-o /tmp/fourj4 && /tmp/fourj4. PASS 7351905 for Q in [27/32,29/32].
Together with PREFIX_FLOW this implies Q>29/32. The other
dimensions and tests are unchanged from verify_four_weight.cpp.
An extension to 15/16 hit the width guard near Q=.937408.
This supplies no counterexample.
