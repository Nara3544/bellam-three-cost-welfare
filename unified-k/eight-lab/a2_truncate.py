#!/usr/bin/env python3
"""Truncate CENTER to 80 digits and verify gradient is small enough."""
from decimal import Decimal, getcontext

getcontext().prec = 200

N = 8

# Full 200-digit center from AD Newton
FULL = (
    '0.047606806012353369934031931554705739479824526574573385342828660270294483168210104404195853486839176698966685898770579320665363313073628472502294333671401709340228967259976475834413652637356263241611238',
    '0.059843063658013842377114431833499879832830512679900641440315386217264556408516689800538614978438625412292916544674026571964678333623742675733152423149427228717951765338077788028582521527893123129250141',
    '0.069200357358609298819783279894882993929075121713859799784872026053766871689941721835836411788862361044329637252657240665929742462401091864331859545102926282649186975497975710614447650899028656509587309',
    '0.076061509112473963954803208151698095822887382268198768902020721753326237243327835041416904503791393008665040169929292178584735884238185722440424201244378681343012677997384750816524149713057098069451216',
    '0.081345562837933876250615682044500630723851057352948639688505725957028507413449205654002067323402919357366903362541683016897685639157813972054588334748663939788495863349011433100371210924310421034779480',
    '0.085765195347042558906216211420561949630991594910420212337097595123404966390370228191519483523678712152461555947882289524433576114906588674825283051599528623472854083021147498999750627651166457384919902',
    '0.089806328796111256874735666887541811091194178906451735170499519441002526841591816005412915113474814777317789898587987009698808731678261855110466156064930925205378717645450237714581605914179123156777788',
    '0.91667995119086908174210234181542153474387375314111543669820450766502142833911921883793132023125484254327829986878063605228350612141037761406433174307846482460604016348206487329470697547006168402869045',
)


def truncate(s, digits=80):
    """Truncate decimal string to given digits after the decimal point."""
    if '.' not in s:
        return s
    int_part, dec_part = s.split('.')
    return int_part + '.' + dec_part[:digits]


class AD:
    def __init__(self, v, g=None, H=None):
        if isinstance(v, AD):
            self.v, self.g, self.H = v.v, v.g, v.H
        else:
            self.v = v
            self.g = [Decimal(0)] * N if g is None else g
            self.H = [[Decimal(0)] * N for _ in range(N)] if H is None else H

    @classmethod
    def var(cls, j, val):
        return cls(val, [Decimal(int(i == j)) for i in range(N)])

    def __neg__(self):
        return AD(-self.v, [-a for a in self.g],
                  [[-a for a in row] for row in self.H])

    def __add__(self, other):
        B = AD(other)
        return AD(self.v + B.v, [a + b for a, b in zip(self.g, B.g)],
                  [[a + b for a, b in zip(r, s)] for r, s in zip(self.H, B.H)])

    def __sub__(self, other):
        return self + -AD(other)

    def __rsub__(self, other):
        return AD(other) + -self

    def __mul__(self, other):
        A, B = self, AD(other)
        return AD(A.v * B.v, [A.v * b + B.v * a for a, b in zip(A.g, B.g)],
                  [[A.v * B.H[i][j] + B.v * A.H[i][j] + A.g[i] * B.g[j] + A.g[j] * B.g[i]
                    for j in range(N)] for i in range(N)])

    def inv(self):
        v = 1 / self.v
        vv = v * v
        vvv = 2 * vv * v
        return AD(v, [-vv * g for g in self.g],
                  [[vvv * self.g[i] * self.g[j] - vv * self.H[i][j]
                    for j in range(N)] for i in range(N)])

    def __truediv__(self, other):
        return self * AD(other).inv()

    __radd__ = __add__
    __rmul__ = __mul__


def ratio_ad(al, x):
    q = AD(Decimal(1))
    for a in al:
        q = q * (1 - a)
    M = 1 - q * (1 + x * sum(al))
    SM = AD(Decimal(0))
    SG = AD(Decimal(0))

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = AD(Decimal(1))
            for u in range(i + 1, j):
                s = s * (1 - al[u])
            s = s * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM = SM + W
            SG = SG + q * wg
            tree(i, zz, W)

    tree(7, AD(Decimal(1)), AD(Decimal(1)))
    B = 1 + M * SM
    return B / (B + SG)


if __name__ == "__main__":
    for digits in (60, 70, 80, 90):
        pt = [Decimal(truncate(s, digits)) for s in FULL]
        vars_ = [AD.var(j, pt[j]) for j in range(N)]
        R = ratio_ad(vars_[:7], vars_[7])
        gn = max(abs(v) for v in R.g)
        print(f"digits={digits}: |grad|={float(gn):.3e}, F={float(R.v):.20f}")
        # Check if gradient is small enough for CONST=12, threshold 10^-53
        threshold = Decimal(10) ** -53 / 12
        print(f"  threshold (CONST=12): {float(threshold):.3e}, pass: {gn < threshold}")

    # Print the 80-digit center
    print("\n80-digit CENTER:")
    for s in FULL:
        print(f"    '{truncate(s, 80)}',")
