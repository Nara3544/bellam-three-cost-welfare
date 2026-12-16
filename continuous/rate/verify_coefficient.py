"""Outward fixed-point interval Taylor replay. Python 3.10+, no packages."""
from math import isqrt

assert __debug__
SCALE = 10**50
STEPS, ORDER = 256, 16


class I:
    """Interval with endpoints l/SCALE, h/SCALE; internal constructor takes ticks."""
    __slots__ = ("l", "h")

    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h
        assert type(self.l) is int and type(self.h) is int and self.l <= self.h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        b = val(other)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-val(other))

    def __rsub__(self, other):
        return val(other) - self

    def __mul__(self, other):
        b = val(other)
        a, c = self.l, self.h
        d, e = b.l, b.h
        x = a*d, a*e, c*d, c*e
        return I(min(x)//SCALE, -(-max(x)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = val(other)
        assert b.l > 0
        return self * I(SCALE**2//b.h, -(-SCALE**2//b.l))

    def __rtruediv__(self, other):
        return val(other)/self

    def sqrt(self):
        assert self.l > 0
        return I(isqrt(self.l*SCALE), isqrt(self.h*SCALE)+1)

    def __repr__(self):
        return f'[{self.l},{self.h}]/{SCALE}'


def val(a):
    return a if isinstance(a, I) else I(a*SCALE)


def decimal_cell(s):
    left, right = s.split(".")
    unit = 10**len(right)
    assert SCALE % unit == 0
    t = int(left+right)
    return I(t*(SCALE//unit), (t+1)*(SCALE//unit))


def log_between_1_and_2(x):
    """log x = 2 atanh((x−1)/(x+1)); tail bounded by 3*3^(-121)."""
    assert SCALE < x.l and x.h < 2*SCALE
    z = (x-1)/(x+1)
    p = z
    s = val(0)
    for k in range(60):
        s += p/(2*k+1)
        p *= z*z
    assert 3*SCALE < 3**121
    return 2*s + I(0, 1)


# Enclosures from FAMILY.md. Its second parameter w is denoted a here.
H = decimal_cell('2.119835738676199823830')
a = decimal_cell('0.134733839031959287030')
g = decimal_cell('0.80150373513418632624438539988338877096144671240647')
L = H-1
x = (H-a)/L
b = a/(H-a)
h = b + log_between_1_and_2(x)
s = 1+h
m = (1+b)*x-s     # mean in units of L
assert 0 < b.l < b.h < h.l and m.l > 0
delta = (h-b)/STEPS
span = I(-delta.h, 0)


def conv(A, B, j):
    return sum((A[k]*B[j-k] for k in range(j+1)), val(0))


def jets(t, W0, U0, V0, P0):
    """Normalized Taylor coefficients including derivative of the integral."""
    r = [1/t]
    W, U, V, P = [W0], [U0], [V0], [P0]
    z, k, recip2, root, umg = [], [], [], [], []
    for j in range(ORDER):
        sj = s if j == 0 else val(0)
        z.append(sj-t*W[j]-(W[j-1] if j else 0))
        recip2.append(conv(r,r,j))
        umg.append(U[j]-(g if j == 0 else 0))
        k.append(g*r[j]+conv(umg,recip2,j))
        f = P[j]+2*conv(V,k,j)-conv(z,k,j)
        if j == 0:
            root.append(f.sqrt())
        else:
            rest = sum((root[l]*root[j-l] for l in range(1,j)), val(0))
            root.append((f-rest)/(2*root[0]))
        r.append(-recip2[j]/(j+1))
        W.append((W[j]-s*r[j])/(j+1))
        U.append(-U[j]/(j+1))
        V.append(2*(V[j]-z[j])/(j+1))
        P.append((conv(W,k,j)-g*conv(z,r,j))/(j+1))
    return W,U,V,P,[val(0)]+[root[j]/(j+1) for j in range(ORDER)]


def step(start, whole):
    acc = whole[ORDER]
    for j in range(ORDER-1,-1,-1):
        acc = start[j]-delta*acc
    return acc


# Evaluate W(b) by a one-dimensional Taylor pass; W(t0)≤W(t)≤W(t0)+s*delta/t.
def wcoeff(t, w):
    r = 1/t
    coeffs = [w]
    for j in range(ORDER):
        coeffs.append((coeffs[-1]-s*r)/(j+1))
        r = -r/t
    return coeffs


wb = val(1)
for n in range(STEPS):
    t = h-n*delta
    tc = t+span
    wc = wb-span*s/tc
    wb = step(wcoeff(t,wb),wcoeff(tc,wc))

W, U, V = val(1), ((1-g)*m+g*(1-b))/x, val(1)
kh = g/h+(U-g)/(h*h)
P = 1-h*kh/s+(1-g)*(wb-1)
integral = val(0)
for n in range(STEPS):
    t = h-n*delta
    tc = t+span
    wc = W-span*s/tc
    uc = U/(1+span)
    assert U.l > 0
    zc = s-tc*wc
    # V(t0-u) is a convex combination of V(t0) and Z within the step.
    vc = I(min(V.l,zc.l),max(V.h,zc.h))
    kc = g/tc+(uc-g)/(tc*tc)
    pc = P+span*(wc*kc-g*zc/tc)
    first = jets(t,W,U,V,P)
    whole = jets(tc,wc,uc,vc,pc)
    W,U,V,P,dJ = [step(start,wide) for start,wide in zip(first,whole)]
    integral -= dJ  # t advances towards b, so dJ is negative

assert W.l <= wb.h and wb.l <= W.h
assert integral.l>0
coefficient = g*integral*integral/(2*(s+m*wb))
assert 14064679549108666*SCALE < 10**17*coefficient.l
assert 10**17*coefficient.h < 14064679549108667*SCALE
print("W(b):",wb)
print("Integral:",integral)
print("Coefficient:",coefficient)
print("Certified: 0.14064679549108666 < C < 0.14064679549108667")
