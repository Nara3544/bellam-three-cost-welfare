# Upper mass constraint from the first inactive rank

Use TANGENT_PRICE, with D=L_hi≤1, H total nonroot mass,
M the mass floor in the iteration, W the above-cost floor and
x₀ the final certified first-cost floor. In the argument before
relaxing H to M, retain H. With R the lower bound cq and
J₊ the upper bound on J, one has

    R(1+H)(1+D)² ≤ κD(J₊−H−x₀W).

Indeed x/(1+x)² increases through one, and the charged sum of
positive parts is at most J₊−H−x₀W. Write E=J₊−M−x₀W, using
the value before the shifted tangent subtraction. Rearranging,

    1+H ≤ b(1+M+E)/(a+b),  a=R(1+D)², b=κD.

The ratio increases with b and decreases with a. Round a down,
b up, the product and quotient up. In the code M cancels against
the same stored integer in E. If the upper bound on H falls below
M reject. The ceiling is reset on each box and only used for D≤1.

For any open low buyer BRIDGE (6) bounds the deficit by
min(gw,h(1−w)), w=K(z,u). This is at most gh/(g+h), including
closed buyers with zero deficit by continuity. The aggregate is
therefore at most H gh/(g+h). Use STARTUP's existing joint
concavity and the same chord upper bound on the weighted mean of
h, with β set to the mass ceiling and d set to that chord bound.
The price subtraction is unchanged. Use the minimum with the
other estimates after bounding the cell integral. The h<U guard
is just a cost-saving choice. There is no claim that the ceiling
is active in every cell.
