"""Exact polynomial test of the first-pair flow inequality."""
from math import comb
import sympy as sp

u,v,r,t = sp.symbols('u v r t')
def parts(a,b):
    d = r+a*(1-b)*t
    e = r+a+b*t
    f = r+a*(1-b*t)
    return a*(1-(1-b)*t)*e*f+b*(1-t)*d*(r+a), d*e*f

n,d = parts(u,v)
m,e = parts(v,u)
change = sp.exquo(sp.Poly(m*d-n*e,u,v,r,t),sp.Poly((u-v)*u*v,u,v,r,t))
gap = sp.Poly((r+u+v+1-t)*d*e,u,v,r,t)-change*sp.Poly(r*(r+u)*(r+v)*(1-u)*(1-v),u,v,r,t)
def check(poly):
    coeffs=poly.as_dict()
    for axis in (0,1,3):
        degree=poly.degree(axis)
        result={}
        for key,value in coeffs.items():
            i=key[axis]
            for j in range(i,degree+1):
                target=key[:axis]+(j,)+key[axis+1:]
                factor=comb(degree-i,j-i)*(3**i*10**(degree-i) if axis!=3 else 1)
                result[target]=result.get(target,0)+value*factor
        coeffs=result
    bad=[k for k,x in coeffs.items() if x<0]
    if bad:
        raise ArithmeticError(bad[:6])
    print("PASS first-pair flow", poly.degree_list(), len(coeffs), "coefficients")
check(gap)
