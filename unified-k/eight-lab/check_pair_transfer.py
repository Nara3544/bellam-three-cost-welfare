from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")
k, T, Q = F(568,125), F(462573,100000), F(49,64)
eta = T-k-k*(1-Q)**2/(4*Q)
assert eta == T-k-k*F(225,4*64*49) > 0
print("PASS uniform slack", eta)
