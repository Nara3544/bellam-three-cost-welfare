#!/usr/bin/env python3
"""Exact replay for unified-k/general-lab/effective/README.md.

Pure stdlib, no floating point anywhere (printing uses exact decimal
expansions of the integer ticks).  All arithmetic is outward-rounded
integer interval arithmetic on the 10^50 grid, in the style of
continuous/rate/verify_coefficient.py.

Certifies the limiting constants entering the explicit drop-localization
bound for the eventual unrestricted staircase theorem
(continuous/rate/THEOREM.md), in T = 1 units:

  mu       = inf (E^2 J)' over [a-eps, R0]   (certified > 0)
  y_*      = unique zero of J on [a-eps, R0]  (bracketed)
  M(d)     = -max J over [a-eps, y_*-d]       (certified > 0)
  m(d)     = min  J over [y_*+d, R0]          (certified > 0)
  kappa(d) = -max K over [y_*-d, y_*+d]        (certified > 0)
  E(R0)    = upper bound used in the gap bound

and evaluates the README's activation / full-result conditions on a grid
of illustrative input error levels.  Run:  python3 -B <this file>
"""
assert __debug__
SCALE = 10**50
J_EXP, J_LOG, J_V = 45, 60, 45          # series degrees (tails < 1e-58)
N_CELLS = 16000                          # t-grid cells on [b, h]
NR = 400                                 # r-grid cells on flat/top segments
Q12 = 10**38                             # 1e-12 outward rounding quantum
EPS = SCALE // 200                       # eps = 0.005 (need a - eps > ell)

class I:
    """Interval [l, h] in ticks of 1/SCALE; every op rounds outwards."""
    __slots__ = ("l", "h")
    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h
        assert type(self.l) is int and type(self.h) is int and self.l <= self.h
    def __neg__(self): return I(-self.h, -self.l)
    def __add__(self, o):
        b = val(o); return I(self.l + b.l, self.h + b.h)
    __radd__ = __add__
    def __sub__(self, o): return self + (-val(o))
    def __rsub__(self, o): return val(o) - self
    def __mul__(self, o):
        b = val(o)
        x = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(x)//SCALE, -(-max(x)//SCALE))
    __rmul__ = __mul__
    def __truediv__(self, o):
        b = val(o); assert b.l > 0
        return self * I(SCALE*SCALE//b.h, -(-SCALE*SCALE//b.l))
    def __rtruediv__(self, o): return val(o)/self

def val(x):
    if isinstance(x, I): return x
    assert type(x) is int
    return I(x*SCALE)

def fmt(t):
    """Exact decimal expansion of tick integer t (12 fractional digits)."""
    sign = "-" if t < 0 else ""
    t = abs(t)
    ip, fp = divmod(t, SCALE)
    frac = f"{fp:050d}"[:12]
    return f"{sign}{ip}.{frac}"

def show(name, iv):
    print(f"  {name} in [{fmt(iv.l)}, {fmt(iv.h)}]")

def decimal_iv(s):
    """Certified decimal bound 'd.dd..d' -> [v, v + 10^-k] (FAMILY.md style)."""
    left, right = s.split(".")
    unit = 10**len(right)
    assert SCALE % unit == 0
    t = int(left + right)
    return I(t*(SCALE//unit), (t+1)*(SCALE//unit))

# ---------------- directed transcendentals (integer ticks) ----------------

def _exp_pos_lo(t):
    """floor of exp(t/SCALE) in ticks, for t >= 0 (partial sum of + terms)."""
    s, term = SCALE, SCALE
    for j in range(1, J_EXP+1):
        term = (term*t)//(j*SCALE)
        s += term
    return s

def _exp_pos_hi(t):
    """ceil of exp(t/SCALE) in ticks, for t >= 0 (partial sum + tail)."""
    s, term = SCALE, SCALE
    for j in range(1, J_EXP+1):
        term = -((-term*t)//(j*SCALE))
        s += term
    num = term*t*(J_EXP+2)
    den = (J_EXP+1)*((J_EXP+2)*SCALE - t)
    return s + (-((-num)//den))

def exp_I(x):
    """exp on interval x (increasing)."""
    lo = _exp_pos_lo(x.l) if x.l >= 0 else SCALE*SCALE//_exp_pos_hi(-x.l)
    hi = _exp_pos_hi(x.h) if x.h >= 0 else -((-SCALE*SCALE)//_exp_pos_lo(-x.h))
    return I(lo, hi)

def _log2_interval():
    """log 2 = 2*atanh(1/3) as an interval."""
    z = I(SCALE//3, -((-SCALE)//3))
    p, s = z, I(0)
    for k in range(J_LOG):
        s = s + p/(2*k+1)
        p = p*z*z
    tail = p/(2*J_LOG+1)/(val(1) - z*z)
    return val(2)*s + I(0, tail.h)

LOG2 = _log2_interval()

def _log_unit(u):
    """log on interval u within [1, 2) (ticks in [SCALE, 2*SCALE))."""
    assert u.l >= SCALE and u.h < 2*SCALE
    z = (u - val(1))/(u + val(1))
    p, s = z, I(0)
    for k in range(J_LOG):
        s = s + p/(2*k+1)
        p = p*z*z
    tail = p/(2*J_LOG+1)/(val(1) - z*z)
    return val(2)*s + I(0, tail.h)

def _pow2scale(k):
    """2^k * SCALE exactly (SCALE = 2^50 * 5^50, |k| <= 50 here)."""
    return (SCALE << k) if k >= 0 else (SCALE >> (-k))

def _k_floor(v):
    """k with 2^k * SCALE <= v < 2^(k+1) * SCALE (v > 0 ticks)."""
    k = v.bit_length() - SCALE.bit_length()
    while _pow2scale(k) > v: k -= 1
    while _pow2scale(k+1) <= v: k += 1
    return k

def log_I(v):
    """log on interval v > 0 (increasing), via power-of-two splitting."""
    assert v.l > 0
    if v.h < SCALE:
        return -log_I(I(SCALE*SCALE//v.h, -((-SCALE*SCALE)//v.l)))
    k_lo, k_hi = _k_floor(v.l), _k_floor(v.h)
    if k_lo == k_hi:
        k = k_lo
        if k >= 0:
            u = I(-((-v.l)//(1 << k)), v.h >> k)
        else:
            u = I(v.l << (-k), v.h << (-k))
        # u in [SCALE, 2*SCALE)
        return LOG2*k + _log_unit(u)
    m = _pow2scale(k_hi)                  # power of two inside (v.l, v.h]
    a = log_I(I(v.l, m - 1))
    b = log_I(I(m, v.h))
    return I(min(a.l, b.l), max(a.h, b.h))

def _V_point(t):
    """V(t/SCALE) = sum_{j>=1} (-1)^{j+1} t^j/(j! j) at point tick t >= 0."""
    lo = hi = 0
    term_l = term_h = t
    for j in range(1, J_V+1):
        if j > 1:
            term_l = (term_l*t*(j-1))//(j*j*SCALE)
            term_h = -((-term_h*t*(j-1))//(j*j*SCALE))
        if j % 2 == 1:
            lo += term_l; hi += term_h
        else:
            lo -= term_h; hi -= term_l
    tl = (term_l*t*J_V)//((J_V+1)*(J_V+1)*SCALE)
    th = -((-term_h*t*J_V)//((J_V+1)*(J_V+1)*SCALE))
    return I(lo - th, hi + th)

def V_I(t):
    """V on interval t >= 0 (increasing)."""
    assert t.l >= 0
    return I(_V_point(t.l).l, _V_point(t.h).h)

# ---------------- certified parameters (FAMILY.md / NUMERIC.md, T = 1) ----------------
H = decimal_iv('2.119835738676199823830')
A = decimal_iv('0.134733839031959287030')
G = decimal_iv('0.80150373513418632624438539988338877096144671240647')
LAM = val(1) - G
L = H - val(1)
PF = L/(H - A)                       # p = F(0)
X = (H - A)/L
B = A/(H - A)                        # b
HH = B + log_I(X)                    # h
S = val(1) + HH                      # s
M_DIM = (val(1)+B)*X - S             # mean in units of L
M = L*M_DIM
ELL = LAM*M/(G*PF)                   # ell
R0 = val(10)*H/val(11)
assert A.l - EPS > ELL.h, "need a - eps > ell"

UH = (LAM*M_DIM + G*(val(1)-B))/X

def Gfun(t): return log_I(HH/t) - V_I(HH) + V_I(t)
def W(t):    return exp_I(t - HH) + S*exp_I(t)*Gfun(t)
def Z(t):    return S - t*W(t)
def U(t):    return UH*exp_I(HH - t)
def Kt(t):   return G/t + (U(t) - G)/(t*t)
NH = val(1) - HH*Kt(HH)/S

def N(t):
    """Closed form N(t) = N(h) - int_t^h Kt(u) du (NUMERIC.md section 1)."""
    integ = (G*log_I(HH/t)
             + UH*exp_I(HH)*(exp_I(-t)/t - exp_I(-HH)/HH - Gfun(t))
             + G/HH - G/t)
    return NH - integ

def Pp(t):   return W(t)*Kt(t) - G*Z(t)/t          # P'(t), closed form
PH = val(1) - HH*Kt(HH)/S + LAM*(W(B) - val(1))    # P(h)

def r_of_t(t): return H - (H - A)*exp_I(B - t)
def t_of_r(r): return B + log_I((H - A)/(H - r))

# ---------------- t-grid; backward P; forward potential K ----------------
B0 = (B.l//Q12)*Q12
H0 = -((-HH.h)//Q12)*Q12
taus = [B0 + (i*(H0 - B0))//N_CELLS for i in range(N_CELLS+1)]
assert taus[0] == B0 and taus[-1] == H0
assert B.h <= taus[1]
cells = [I(taus[i], taus[i+1]) for i in range(N_CELLS)]
dw = [taus[i+1] - taus[i] for i in range(N_CELLS)]

Wc = [W(c) for c in cells]
Zc = [S - c*Wc[i] for i, c in enumerate(cells)]
Ktc = [Kt(c) for c in cells]
Nc = [N(c) for c in cells]
Ppc = [Wc[i]*Ktc[i] - G*Zc[i]/cells[i] for i in range(N_CELLS)]

i_top = next(i for i in range(N_CELLS) if taus[i] <= HH.l and HH.h <= taus[i+1])
assert taus[i_top] > B.h
# Point enclosures carry accumulated error only; cell enclosures add the
# genuine within-cell variation but are never fed back into the recursion.
Ppoint = [None]*(i_top+1)
Pcell = [None]*(i_top+1)
Ppoint[i_top] = PH - I(0, dw[i_top])*Ppc[i_top]   # P at taus[i_top] via h
Pcell[i_top] = Ppoint[i_top]
for i in range(i_top-1, -1, -1):
    Ppoint[i] = Ppoint[i+1] - I(dw[i])*Ppc[i]      # full-cell integral
    Pcell[i] = Ppoint[i+1] - I(0, dw[i])*Ppc[i]    # partial-cell integral

Jcell = [Pcell[i] - Zc[i]*Ktc[i] for i in range(i_top+1)]
Kpoint = [None]*(i_top+1)
Kcell = [None]*(i_top+1)
Kcell[0] = I(0, dw[0])*Jcell[0]      # anchor: potential K(a) = 0 (POSTING §4)
Kpoint[1] = Kcell[0]                 # K at taus[1] (length taus[1]-b <= dw[0])
for i in range(1, i_top+1):
    Kcell[i] = Kpoint[i] + I(0, dw[i])*Jcell[i]
    if i+1 <= i_top:
        Kpoint[i+1] = Kpoint[i] + I(dw[i])*Jcell[i]

# ---------------- flat segment [ell, a] and top segment [1, R0] ----------------
Da = Pcell[0] - W(B)*N(B)                     # D(a) = P(b) - W(b) N(b)
wa = Z(B)*(H - A)                             # w(a)
Wb = W(B)

def seg_la(r):
    """(E, N, N', w, J, (E^2 J)') at price interval r within [ell, a]."""
    E = PF*r
    Nl = G - LAM*M/(PF*r)
    Npl = LAM*M/(PF*r*r)
    w = wa + Wb*(A - r)
    J = Wb*Nl + Da - w*Npl
    Aadj = E*Npl - (G - Nl)*PF
    E2Jp = val(2)*E*(G*(Wb*PF) + Wb*Aadj + PF*Da)
    return E, Nl, Npl, w, J, E2Jp

E1 = L*HH
C1 = E1*E1*(Kt(HH)/L)                         # E(1)^2 N'(1-)
EH = L*S
Dtop = LAM*(Wb - val(1))

def seg_1R0(r):
    """(E, N, N', w, J, (E^2 J)') at price interval r within [1, R0]."""
    E = E1 + (r - val(1))
    Nn = val(1) - C1*(val(1)/E - val(1)/EH)
    Np = C1/(E*E)
    w = H - r
    J = Nn + Dtop - w*Np
    E2Jp = val(2)*E*(Nn + Dtop + E*Np)
    return E, Nn, Np, w, J, E2Jp

def seg_a1_cell(i):
    """(E, F, f, N, N', w, D, J, (E^2 J)', K) over t-cell i (price in [a,1])."""
    c = cells[i]
    d = H - r_of_t(c)
    E = L*c
    F = L/d
    f = L/(d*d)
    Np = Ktc[i]/d
    Nn = Nc[i]
    w = Zc[i]*d
    D = Pcell[i] - Wc[i]*Nn
    Aadj = E*Np - (G - Nn)*F
    E2Jp = val(2)*E*(G*(Wc[i]*F - w*f) + Wc[i]*Aadj + F*D)
    return E, F, f, Nn, Np, w, D, Jcell[i], E2Jp, L*Kcell[i]

# ---------------- consistency checks ----------------
Nb, Nb_flat = N(B), G - LAM*M_DIM/B
assert Nb.l <= Nb_flat.h and Nb_flat.l <= Nb.h, "N(b) closed form mismatch"
K1 = L*Kcell[i_top]
print("parameters (T = 1 units):")
show("H", H); show("a", A); show("g", G); show("ell", ELL)
print(f"  a - ell >= {fmt(A.l - ELL.h)};  eps = {fmt(EPS)};  a - eps > ell certified")
show("R0", R0); show("p = F(0)", PF)
print("consistency:")
show("K(1) (analytic 0)", K1)
assert K1.l > -SCALE//20 and K1.h < SCALE//20, "K(1) consistency failed"
Ja = Jcell[0]
assert Ja.h < 0
show("J(a)", Ja)
Ja_eps = seg_la(I(A.l - EPS))[4]
assert Ja_eps.h < 0
show("J(a-eps)", Ja_eps)
JR0 = seg_1R0(I(R0.l))[4]
assert JR0.l > 0
show("J(R0)", JR0)
show("N(a)", N(B)); show("N(1)", NH); show("D(a)", Da)
show("W(b)", Wb); show("E(a)", L*B); show("E(1)", E1)
show("E(R0)", seg_1R0(I(R0.l))[0])
show("N'(a+)", Kt(B)/(H - A)); show("N'(1-)", Kt(HH)/L)

# ---------------- y_* bracket ----------------
below = [i for i in range(i_top+1) if Jcell[i].h < 0]
above = [i for i in range(i_top+1) if Jcell[i].l > 0]
straddle = [i for i in range(i_top+1) if Jcell[i].l <= 0 <= Jcell[i].h]
assert straddle and below and above
i_first, i_last = straddle[0], straddle[-1]
assert all(i < i_first for i in below) and all(i > i_last for i in above)
assert straddle == list(range(i_first, i_last+1))
y_lo = r_of_t(I(taus[i_first])).l
y_hi = r_of_t(I(taus[i_last+1])).h
print(f"y_* in [{fmt(y_lo)}, {fmt(y_hi)}]  width={fmt(y_hi-y_lo)}")
assert 0 < y_hi - y_lo < SCALE//200

# ---------------- helpers over price intervals (ticks) ----------------
def cells_overlapping(tlo, thi):
    return [i for i in range(i_top+1) if taus[i+1] >= tlo and taus[i] <= thi]

def rcells(rlo, rhi):
    return [I(rlo + (rhi-rlo)*j//NR, rlo + (rhi-rlo)*(j+1)//NR) for j in range(NR)]

def maxJ_over(rlo, rhi):
    best = None
    if rlo < A.h:
        for c in rcells(rlo, min(rhi, A.h)):
            v = seg_la(c)[4].h
            best = v if best is None else max(best, v)
    if rhi > A.l and rlo < SCALE:
        ta = t_of_r(I(max(rlo, A.l))); tb = t_of_r(I(min(rhi, SCALE)))
        for i in cells_overlapping(ta.l, tb.h):
            v = Jcell[i].h
            best = v if best is None else max(best, v)
    if rhi > SCALE:
        for c in rcells(max(rlo, SCALE), rhi):
            v = seg_1R0(c)[4].h
            best = v if best is None else max(best, v)
    return best

def minJ_over(rlo, rhi):
    best = None
    if rlo < A.h:
        for c in rcells(rlo, min(rhi, A.h)):
            v = seg_la(c)[4].l
            best = v if best is None else min(best, v)
    if rhi > A.l and rlo < SCALE:
        ta = t_of_r(I(max(rlo, A.l))); tb = t_of_r(I(min(rhi, SCALE)))
        for i in cells_overlapping(ta.l, tb.h):
            v = Jcell[i].l
            best = v if best is None else min(best, v)
    if rhi > SCALE:
        for c in rcells(max(rlo, SCALE), rhi):
            v = seg_1R0(c)[4].l
            best = v if best is None else min(best, v)
    return best

def maxK_over(rlo, rhi):
    assert rlo > A.h and rhi < SCALE
    ta = t_of_r(I(rlo)); tb = t_of_r(I(rhi))
    best = None
    for i in cells_overlapping(ta.l, tb.h):
        v = (L*Kcell[i]).h
        best = v if best is None else max(best, v)
    return best

# ---------------- mu = inf (E^2 J)' over [a-eps, R0] ----------------
mu_lo = None
for c in rcells(A.l - EPS, A.h):
    v = seg_la(c)[5].l
    mu_lo = v if mu_lo is None else min(mu_lo, v)
ta = t_of_r(I(A.l)); tb = t_of_r(I(SCALE))
for i in cells_overlapping(ta.l, tb.h):
    v = seg_a1_cell(i)[8].l
    mu_lo = min(mu_lo, v)
for c in rcells(SCALE, R0.h):
    v = seg_1R0(c)[5].l
    mu_lo = min(mu_lo, v)
print(f"mu >= {fmt(mu_lo)}")
assert mu_lo > 0, "mu must be positive"

ER0_hi = seg_1R0(I(R0.h))[0].h
print(f"E(R0) <= {fmt(ER0_hi)}")
gap_hi = -((-(ER0_hi*ER0_hi))//mu_lo)          # ceil(E(R0)^2 / mu_lo)
print(f"gap coefficient E(R0)^2/mu <= {fmt(gap_hi)}")

# ---------------- M(d), m(d), kappa(d) ----------------
print("localization constants:")
results = {}
for dnum, dden in [(1, 20), (1, 10), (1, 5)]:
    d = SCALE*dnum//dden
    assert y_lo - d > A.h, f"window below a at delta={dnum}/{dden}"
    assert y_hi + d < SCALE, f"window above 1 at delta={dnum}/{dden}"
    M_lo = -maxJ_over(A.l - EPS, y_hi - d)
    m_lo = minJ_over(y_lo + d, R0.h)
    kap_lo = -maxK_over(y_lo - d, y_hi + d)
    results[(dnum, dden)] = (M_lo, m_lo, kap_lo)
    print(f"  delta={dnum}/{dden}: M >= {fmt(M_lo)}  m >= {fmt(m_lo)}  kappa >= {fmt(kap_lo)}")
    assert M_lo > 0 and m_lo > 0 and kap_lo > 0

# ---------------- activation / full-result table (illustrative inputs) ----------------
print("illustrative input levels e (activation: e < M and e < m;")
print("full result additionally: Motion-3 budget B3 + E_K < kappa):")
for dnum, dden in [(1, 20), (1, 10), (1, 5)]:
    M_lo, m_lo, kap_lo = results[(dnum, dden)]
    row = []
    for e_num in [5, 10, 20, 40]:
        e = SCALE*e_num//100
        act = (e < M_lo) and (e < m_lo)
        gap = -((-(gap_hi*2*e))//SCALE)
        row.append(f"e={e_num/100:.2f} act={act} gap<={fmt(gap)}")
    print(f"  delta={dnum}/{dden} kappa>={fmt(kap_lo)}: " + "; ".join(row))

print("ALL CERTIFICATIONS PASSED")
