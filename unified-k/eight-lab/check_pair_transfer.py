from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")
k, T, Q = F(568,125), F(462573,100000), F(49,64)
eta = T-k-k*(1-Q)**2/(4*Q)
assert eta == T-k-k*F(225,4*64*49) > 0
print("PASS uniform slack", eta)

# Regression for the shared denominator, scaling and variance formula.
count = 0
for i in range(1, 10):
    for j in range(1, 10):
        u,v = F(i,100), F(j,100)
        Q = 1-u-v
        c,b,q = F(1,10), F(1,5), F(3,5)
        w = u*c+v*b
        xi = w/(1-w)
        s = (1+xi)*b-xi
        a = s/(s+xi)
        H = F(1,5)
        M = H*(1+xi)-xi
        tc,tb = (H/(T*q*a*d) for d in (c,b))
        assert 0 < tb < tc < 1
        lc,lb = u*c/w,v*b/w
        t = H*(u+v)/(T*q*a*w)
        assert t == lc*tc+lb*tb
        for U in (s,(1+s)/2,F(1)):
            z = (U+xi)/(1+xi)
            assert (Q*z+u*(z-c)+v*(z-b))*(1+xi)==U
            actual = (1+xi)*T*(u*(z-c)*(1-tc)+v*(z-b)*(1-tb))
            def bound(B):
                return xi*T*((1-t)*(B*t-1)-B*lc*lb*(tc-tb)**2)
            assert actual == bound(T*q*a*(U+xi)/(M+xi)) <= bound(T*q*U/(M+xi))
            count += 1
print('PASS two-atom identities',count)

# Improved uniform estimate from x + Q/x >= 2 sqrt(Q).
r = F(173205,100000)
assert r*r < 3
assert T-k-k*(F(7,4)-r) == F(413,2500000) > 0
assert F(37,64) < F(117,200)
print('PASS Q >= 3/4', F(413,2500000))
