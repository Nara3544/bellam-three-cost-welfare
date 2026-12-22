#!/usr/bin/env python3
"""Rebuild the two count-parametric checkers from the reviewed k=9 sources.

Every N-dependent expression of ../single-nine is rewritten in V=1/N, so that
V=0 is the limit of all finite counts. Nothing else changes except the cap,
the outer t interval and the optimal tie multiplier 9a/(10(N-1)).
`python3 make_sources.py` writes the files, `--check` compares them.
"""
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "single-nine"
PINS = {}

COMMON = [
    ("I K=I(448146)/100000,", "I K=I(CAP_NUM)/CAP_DEN,"),
    ("I N=7, L=t-sq(t)/(2*N)+sq(t)*t/(6*sq(N));",
     "I V=I(V_NUM)/V_DEN, L=t-sq(t)*V/2+sq(t)*t*sq(V)/6;"),
    ("+sq(t)/(2*N)-sq(t)*t/(6*sq(N)),", "+sq(t)*V/2-sq(t)*t*sq(V)/6,"),
    ("I(a.l)*(N-1)/(2*N)", "I(a.l)*(1-V)/2"),
]
SHARED = COMMON + [
    ("(N-2)/(N-1)*(", "(1-2*V)/(1-V)*("),
    ("(N-2)*sq(L)*L/(4*N*(R+L))", "(1-2*V)*sq(L)*L/(4*(R+L))"),
    ("sq(integral)/(2*N)", "sq(integral)*V/2"),
    ("int main(){I x[]={{.21875,.3515625},", "int main(){I x[]={{T_LO,T_HI},"),
    ("run(x);x[0]={.40625,.5625};run(x);", "run(x);"),
]
WEIGHTED = COMMON + [
    ("I coeff=I(92125)/571056, triple=I(35)/343;",
     "I coeff=I(C_NUM)/1000000000, triple=I(D_NUM)/1000000000;"),
    ("I(a.l)/(N-1)))", "9*I(a.l)*V/(10*(1-V))))"),
    ("(lambda*I(a.l)/N-sq(lambda)*(N-1)*5/(9*N))",
     "(lambda*I(a.l)*V-sq(lambda)*(1-V)*5/9)"),
    ("sq(length)/(2*N)", "sq(length)*V/2"),
    ("int main(){I x[]={{.3515625,.40625},", "int main(){I x[]={{T_LO,T_HI},"),
]


def build(name, rules):
    text = (PARENT / name).read_text()
    for old, new in rules:
        assert text.count(old) == 1, (name, old, text.count(old))
        text = text.replace(old, new)
    body = text[text.index("bool test("):text.index("long long n;")]
    import re
    assert not re.search(r"\bN\b", body), "an N-dependent term was missed"
    return text


if __name__ == "__main__":
    for name, rules in (("verify_shared.cpp", SHARED), ("verify_weighted.cpp", WEIGHTED)):
        text = build(name, rules)
        target = HERE / name
        if "--check" in sys.argv:
            assert target.read_text() == text, name
        else:
            target.write_text(text)
        print("PASS", name, sha256(text.encode()).hexdigest())
