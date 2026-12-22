#!/usr/bin/env python3
"""Deep trace of the WEIGHTED checker at the unresolved box midpoint.

Runs all 6 iterations with float arithmetic (matching C++ point evaluation)
and records the slack of every inequality at every iteration.
"""
from math import sqrt

# Midpoint values (float)
t = 0.37420539557933807
c = 0.03503695409744978
u = 0.022814957424998283
H = 1.9512254744768143
yy = 1.2870254516601562

K = 4.433
N = 9.0
coeff = 366424499/2034453824
triple = 28/243

Q_ = 1.0 - u
R = c * Q_ / (1.0 - c)

C = 1.0
for i in range(10, 0, -1):
    C = 1.0 + t * C / i
C = C + 1e-9

L = t - t**2/(2*N) + t**3/(6*N**2)
B = C / (1.0 - c)
d = (C - 1.0 - t + c*(t + u))/(1.0 - c) + t**2/(2*N) - t**3/(6*N**2)

b1 = d / (K * R)
b2 = 1.0 - 2.0*u/(3.0*R)
b = max(b1, b2)

e = L - R * H
A = R * C / (Q_ ** 2)
Y = min(K * e, yy)

r = 1.0 - sqrt(b)
cost = max(0.0, u - R*r) * C / (K * Q_ * r**2)

G = L + coeff*triple*L**3/(coeff*R + triple*L)

y = max(yy, (2.0+R)*A*(1.0+H)/(1.0+u))

print("=== Initial values ===")
print(f"t={t:.10f} c={c:.10f} u={u:.10f} H={H:.10f} yy={yy:.10f}")
print(f"Q={Q_:.10f} R={R:.10f} C={C:.10f}")
print(f"L={L:.10f} B={B:.10f} d={d:.10f} b={b:.10f}")
print(f"e={e:.10f} A={A:.10f} Y={Y:.10f}")
print(f"r={r:.10f} cost={cost:.10f} G={G:.10f} y={y:.10f}")

print("\n=== Six iterations ===")
for j in range(6):
    print(f"\n--- Iteration {j} ---")
    print(f"  Entry: y={y:.10f} Y={Y:.10f} b={b:.10f} d={d:.10f} e={e:.10f}")

    # Check y <= Y
    slack_yY = Y - y
    print(f"  [1] y<=Y: slack={slack_yY:.10e} {'TIGHT' if abs(slack_yY) < 1e-12 else ''}")
    if y > Y:
        print(f"  REJECT: y>Y")
        break

    s = u * y / (K * R * H)
    if s >= 1.0:
        print(f"  REJECT: s>=1 ({s:.10f})")
        break

    w = 1.0 - s
    total = H + u * y / (K * R * w)
    z = 1.0 - b / (w ** 2)
    print(f"  s={s:.10f} w={w:.10f} total={total:.10f} z={z:.10f}")

    if z <= 0.0:
        print(f"  REJECT: z<=0")
        break

    y_new1 = A*(1.0+total)/z
    y_new2 = (2.0+R)*A*(1.0+total)/(1.0+u)
    y = max(y, y_new1, y_new2)
    print(f"  y updated: max(y, {y_new1:.10f}, {y_new2:.10f}) = {y:.10f}")

    if Y <= 0.0:
        print(f"  REJECT: Y<=0")
        break

    bh = w**2 * (1.0 - A*(1.0+total)/Y)
    slack_bhb = bh - b
    print(f"  bh={bh:.10f}")
    print(f"  [2] bh>=b: slack={slack_bhb:.10e}")
    if bh < b:
        print(f"  REJECT: bh<b")
        break

    tau = u / (R * (1.0 - bh))
    cap = e * (1.0 + u * bh / (Q_ * (1.0 - bh)))
    val_tau = 4.0*(tau - 1.0)*cap
    print(f"  tau={tau:.10f} cap={cap:.10f}")
    print(f"  [3] 4(tau-1)cap>=1: val={val_tau:.10f}")
    if val_tau < 1.0:
        print(f"  REJECT: 4(tau-1)cap<1")
        break

    b_new = 1.0 - u/(R*(1.0 + (1.0 + (1.0-bh)/(1.0+3.0*bh))/(4.0*cap)))
    b_old = b
    b = max(b, b_new)
    print(f"  b: {b_old:.10f} -> {b:.10f} (delta={b-b_old:.10e})")

    if b > bh:
        print(f"  REJECT: b>bh ({b:.10f} > {bh:.10f})")
        break

    lhs8 = B
    rhs8 = K*(G - R*b*total) + u*Y
    slack8 = rhs8 - lhs8
    print(f"  [4] B<=K(G-Rb*total)+uY: slack={slack8:.10e}")
    if lhs8 > rhs8:
        print(f"  REJECT: B>K(G-Rb*total)+uY")
        break

    a = max(B/(K+1.0), B - 1.0 - R*(1.0 + K*bh))
    dh = (K*G + u*Y - B)/total
    slack_dhd = dh - d
    print(f"  a={a:.10f} dh={dh:.10f} d={d:.10f}")
    print(f"  [5] dh>=d: slack={slack_dhd:.10e}")
    if dh < d:
        print(f"  REJECT: dh<d")
        break

    a = max(a, B - 1.0 - R - dh)
    a = max(a, R*H + y/K)
    slack_aL = L - a
    print(f"  a updated: {a:.10f}")
    print(f"  [6] a<=L: slack={slack_aL:.10e}")
    if a > L:
        print(f"  REJECT: a>L")
        break

    den = R + 1.0 + a*(N-1.0)/(2.0*N) - a/L
    slack_Hden = H - a/den if den > 0 else float('-inf')
    print(f"  den={den:.10f}")
    print(f"  [7] H>=a/den: slack={slack_Hden:.10e}")
    if den <= 0.0 or H < a/den:
        print(f"  REJECT: den<=0 or H<a/den")
        break

    rhs12 = 1.0 + a - R*H + cost*(1.0+H)
    slack12 = H - rhs12
    print(f"  [8] H>=1+a-RH+cost(1+H): slack={slack12:.10e}")
    if H < rhs12:
        print(f"  REJECT: H<1+a-RH+cost(1+H)")
        break

    shift = sqrt(max(0.0, 2.0*(L - a)))
    print(f"  shift={shift:.10f} a={a:.10f} (shift<a: {shift<a})")

    if shift < a:
        x = (a - shift)/(R + shift)
        v = x/(2.0+x)
        lg = 2.0*v*(1.0 + v**2/3.0 + v**4/5.0 + v**6/7.0)
        integral = lg + shift/(R+shift)
        
        # Current lambda cap
        lambda_old = min(1.0, min(shift**2/(R*(1.0+R)), a/(N-1.0)))
        # Proposed new lambda cap
        lambda_new = min(1.0, min(shift**2/(R*(1.0+R)), 9.0*a/(10.0*(N-1.0))))
        
        bonus_old = (lambda_old*a/N - lambda_old**2*(N-1.0)*5.0/(9.0*N))/(R+shift)**2
        bonus_new = (lambda_new*a/N - lambda_new**2*(N-1.0)*5.0/(9.0*N))/(R+shift)**2
        
        M = R + shift
        extra = shift**2 * shift/(3.0*M**2*(1.0+M))
        length = integral + shift**2/(2.0*M*(1.0+M))
        deep = max(0.0, (B + d*total - u*Y)/K - (B - 1.0 - R - d))/(R + 1.0 + L)
        
        H_bound_old = integral + length**2/(2.0*N) + bonus_old + extra + deep
        H_bound_new = integral + length**2/(2.0*N) + bonus_new + extra + deep
        
        print(f"  integral={integral:.10f}")
        print(f"  lambda_old={lambda_old:.10f} lambda_new={lambda_new:.10f}")
        print(f"  bonus_old={bonus_old:.10f} bonus_new={bonus_new:.10f} (delta={bonus_new-bonus_old:.10e})")
        print(f"  extra={extra:.10f} deep={deep:.10f}")
        print(f"  length^2/(2N)={length**2/(2.0*N):.10f}")
        print(f"  [9] H>=H_bound (old): H={H:.10f} H_bound={H_bound_old:.10f} slack={H-H_bound_old:.10e}")
        print(f"  [9] H>=H_bound (new): H={H:.10f} H_bound={H_bound_new:.10f} slack={H-H_bound_new:.10e}")
        
        if H < H_bound_old:
            print(f"  REJECT (old): H<H_bound")
            # Check if new bonus would also reject
            if H < H_bound_new:
                print(f"  REJECT (new): H<H_bound (also rejected with improved bonus)")
            else:
                print(f"  SURVIVES (new): improved bonus not enough to reject")
            break
        else:
            # Check if new bonus would cause rejection
            if H < H_bound_new:
                print(f"  *** NEW BONUS CAUSES REJECTION (old survived) ***")
    
    rl = max(0.0, 1.0 - sqrt(bh))
    benefit = rl**2 * (1.0 + y/K) + max(0.0, u - R*r)*C*(1.0+H)/(K*Q_)
    kr = R * (B + d*total) / (G + u*e)
    print(f"  rl={rl:.10f} benefit={benefit:.10f} kr={kr:.10f}")

    d_old = d
    d = max(d, kr * b)
    print(f"  d: {d_old:.10f} -> {d:.10f} (delta={d-d_old:.10e})")
    
    e = min(e, B - 1.0 - R - d - R*H)
    Y = min(Y, K * e)
    print(f"  e={e:.10f} Y={Y:.10f}")

    if Y < y:
        print(f"  REJECT: Y<y ({Y:.10f} < {y:.10f})")
        break

    phi = 1.0 - b/w
    lhs15 = B + d*H
    rhs15 = K*G + u*Y*phi
    slack15 = rhs15 - lhs15
    print(f"  [10] B+dH<=KG+uY*phi: slack={slack15:.10e}")
    if lhs15 > rhs15:
        print(f"  REJECT: B+dH>KG+uY*phi")
        break

    lhs16 = u*Y*phi
    rhs16 = kr*benefit
    slack16 = lhs16 - rhs16
    print(f"  [11] uY*phi>=kr*benefit: slack={slack16:.10e} {'NEAR-TIGHT' if slack16 < 1e-3 else ''}")
    if lhs16 < rhs16:
        print(f"  REJECT: uY*phi<kr*benefit")
        break

    if u > 0.0 and phi > 0.0:
        y = max(y, kr*benefit/(u*phi))

    ymax = H + u*Y/d
    disc = Y*(Y - A*(1.0+total))/b
    if disc < 0.0:
        print(f"  REJECT: disc<0")
        break

    ymax = min(ymax, H + u*sqrt(disc)/kr)
    excess = u*bh*(1.0+ymax)/(1.0-bh) - Q_
    print(f"  ymax={ymax:.10f} excess={excess:.10f}")

    if excess < 0.0:
        cap2 = min(e, Y*R/kr) + A*excess/K
        if cap2 <= 0.0:
            print(f"  REJECT: cap2<=0")
            break
        gain = 1.0 + (1.0-bh)/(1.0+3.0*bh)
        b_new2 = 1.0 - u/(R*(1.0 + gain/(4.0*cap2)))
        b_old2 = b
        b = max(b, b_new2)
        print(f"  b (cap2): {b_old2:.10f} -> {b:.10f} (delta={b-b_old2:.10e})")
        if b > bh:
            print(f"  REJECT: b>bh (after cap2)")
            break

    lhs20 = B + d*total
    rhs20 = K*G + u*Y
    slack20 = rhs20 - lhs20
    print(f"  [12] B+d*total<=KG+uY: slack={slack20:.10e}")
    if lhs20 > rhs20:
        print(f"  REJECT: B+d*total>KG+uY")
        break

    upper = 1.0 - A*(1.0+total)/Y
    slack_upper = upper - b
    print(f"  [13] upper>=b: upper={upper:.10f} b={b:.10f} slack={slack_upper:.10e}")
    if Y < y or upper < b:
        print(f"  REJECT: Y<y or upper<b")
        break

    if u > 0.0:
        upper2 = 1.0 - A*(1.0+total)/Y
        if upper2 <= 0.0:
            print(f"  REJECT: upper<=0")
            break
        Y_new = K*R*H/u * (1.0 - sqrt(b/upper2))
        Y = min(Y, Y_new)
        if Y < y:
            print(f"  REJECT: Y<y (after update)")
            break

    upper3 = 1.0 - A*(1.0+total)/Y
    if upper3 < b:
        print(f"  REJECT: upper<b (repeat)")
        break

    loss = 0.0
    if u > 0.0:
        xm = R/u * (1.0 - sqrt(b/upper3))
        m = min(xm, 1.0)
        loss = y/K * (1.0/(R+m) - 1.0/(R+1.0)) + max(0.0, a - R*H)/(R+1.0)

    lhs26 = C/(Q_**2) + (C/(Q_**2) - 1.0)*total
    rhs26 = K*bh*(H - loss) + u*Y/R
    slack26 = rhs26 - lhs26
    print(f"  [14] final: slack={slack26:.10e}")
    if lhs26 > rhs26:
        print(f"  REJECT: final")
        break

print("\n=== Done ===")
