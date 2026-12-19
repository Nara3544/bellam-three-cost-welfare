# Keeping the prefix charge in the total weight ceiling

Use SPLIT_BUDGET, with lower bounds h₀>0, c₀≤c, W₀≤W,
U₀≤U all nonnegative. For η as in PREFIX_FLOW put

    z₀=z−Q(c₀−h₀)₊W₀−ηU₀/κ.

Then QY≤z₀−Qh₀H. Applying CONTACT_MEAN gives

    4h₀ C(1+H) ≤ κ(z₀−Qh₀H),
    H ≤ (κ z₀−4h₀ C)/(4h₀ C+κ Qh₀).

Use upper z₀ through the entire ratio, including when taking
the lower bounds on Y/H and X/H. In verify_five_ceiling.cpp
the first-cost bound can increase before the second use of
the ceiling. The earlier net remains a valid upper bound with
the same h₀. The positive numerator test precedes division
by the upper ceiling.
