#!/usr/bin/env python3
"""Independent outward Decimal replay of the projected-seller auxiliary certificate."""
import hashlib
import json
import sys
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path


LOW = Context(prec=46, rounding=ROUND_FLOOR)
HIGH = Context(prec=46, rounding=ROUND_CEILING)
ZERO, ONE = D(0), D(1)
SCALE = 10**12
EXPECTED_SHA = "517533963885e94853b7d59e7c1b4c0705388f0e02983100b02aaa11732bdbb0"


def point(x):
    return D(x), D(x)


def add(x, y):
    return LOW.add(x[0], y[0]), HIGH.add(x[1], y[1])


def sub(x, y):
    return LOW.subtract(x[0], y[1]), HIGH.subtract(x[1], y[0])


def mul(x, y):
    return (
        min(LOW.multiply(u, v) for u in x for v in y),
        max(HIGH.multiply(u, v) for u in x for v in y),
    )


def div(x, y):
    assert y[0] > 0
    return mul(x, (LOW.divide(ONE, y[1]), HIGH.divide(ONE, y[0])))


def total(terms):
    out = point(0)
    for term in terms:
        out = add(out, term)
    return out


def log(x):
    assert x[0] > 0
    # Decimal.ln is correctly rounded with ROUND_HALF_EVEN, regardless of the
    # context rounding mode. Adjacent representable values enclose the result.
    return (
        x[0].ln(context=LOW).next_minus(context=LOW),
        x[1].ln(context=HIGH).next_plus(context=HIGH),
    )


def exp(x):
    # Decimal.exp is likewise correctly rounded with ROUND_HALF_EVEN.
    return (
        x[0].exp(context=LOW).next_minus(context=LOW),
        x[1].exp(context=HIGH).next_plus(context=HIGH),
    )


def value(i):
    # Exact here: the stored integer has far fewer than 28 digits.
    return point(D(i).scaleb(-12))



BANDS = ((24,60,3), (29,70,3), (30,80,1), (32,80,0),
         (36,90,0), (42,100,0), (48,115,0), (54,130,0))

def verify(data):
    A = div(point(501), point(124))
    a = div(point(124), point(501))
    left, pos, count = 20*SCALE, 0, 0
    least = None
    for cap, mu0, epsilon in BANDS:
        bandmargin = None
        while left < cap*SCALE:
            U, mu, k, rows = data[pos]
            assert all(type(r) is int for r in (U,mu,k))
            assert left < U <= cap*SCALE and 0 <= k < len(rows)
            assert 100*mu*left >= mu0*U*SCALE
            T, X, p = map(list,zip(*rows,strict=True))
            assert all(type(r) is int for r in T+X+p)
            T.append(U); X.append(SCALE); p.append(0)
            n = len(rows)
            assert T[0] == SCALE and T[k] < left
            upper, M = value(U), value(mu)
            hs, x, t, floors = [], list(map(value,X)), list(map(value,T)), list(map(value,p))
            Y = [point(0)]*(n+1)
            for i in range(n):
                spacing=T[i+1]-T[i]
                assert spacing>0 and X[i]>=X[i+1] and p[i]>=0
                hs.append(value(spacing))
                if p[i]:
                    assert p[i] <= left-T[i]
                    y=div(sub(sub(value(left),t[i]),floors[i]),floors[i])
                    assert mul(add(t[i],floors[i]),exp(y))[0]>=add(value(left),A)[1]
            # Integrate each pair-reference cell analytically in the p_j axis:
            # ∫ X_i/t² dt = X_i (t_{i+1}-t_i)/(t_i t_{i+1}).
            increments=[div(mul(x[i],hs[i]),mul(t[i],t[i+1])) for i in range(n)]
            for i in range(n-1,-1,-1):
                Y[i]=add(Y[i+1],increments[i])
            B=point(0); mass=x[0]
            R=mul(point(-1),mul(M,mass))
            loss=add(sub(point(1),upper),mul(M,add(upper,A)))
            envelope=[]
            for i in range(n):
                h=hs[i]
                # Reference cost + the full signed logarithmic correction.
                loss=add(loss,mul(upper,sub(div(h,t[i+1]),mul(B,increments[i]))))
                B=add(B,div(h,x[i]))
                mass=add(mass,mul(h,x[i]))
                next_R=sub(mul(mul(upper,B),Y[i+1]),mul(M,mass))
                loss=sub(loss,mul(next_R,log(div(x[i],x[i+1]))))
                curvature=div(mul(mul(upper,h),h),mul(point(4),mul(t[i],t[i])))[1]
                # Round the two envelope heights upward first. Reuse these
                # very same dominating heights everywhere below.
                wl=max(ZERO,HIGH.add(R[1],curvature))
                wr=max(ZERO,HIGH.add(next_R[1],curvature))
                area=div(mul(h,add(point(wl),point(wr))),point(2))
                envelope.append((wl,wr,area))
                R=next_R
            loss=sub(loss,mul(M,mass))
            C=point(0)
            for i in range(n-1,-1,-1):
                wl,wr,area=envelope[i]
                C=add(C,area)
                if i<k:
                    assert p[i+1]>0
                    loss=add(loss,div(area,floors[i+1]))
                elif C[1]>0:
                    assert p[i+1]>0 and T[i+1]<left
                    difference=sub(div(C,floors[i+1]),point(min(wl,wr)))
                    loss=add(loss,mul(div(hs[i],floors[i+1]),point(max(ZERO,difference[1]))))
                if i==k:
                    assert p[k]>0
                    loss=add(loss,div(C,floors[k]))
            target=add(add(point(1),mul(a,upper)),div(point(epsilon),point(100)))
            margin=LOW.subtract(target[0],loss[1])
            assert margin>0, (left,U,margin)
            count+=n; pos+=1; left=U
            bandmargin=margin if bandmargin is None else min(margin,bandmargin)
        assert left==cap*SCALE and bandmargin is not None
        least=bandmargin if least is None else min(least,bandmargin)
        print("Band ending at",cap,"minimum independent margin",bandmargin)
    assert pos==len(data) and left==54*SCALE
    print("Independent projected check verified",pos,"intervals,",count,"cells.")
    print("Global minimum independent strict margin:",least)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    raw=Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==EXPECTED_SHA
    verify(json.loads(raw))
