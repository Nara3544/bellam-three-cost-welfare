"""Additional mixed reciprocal trials. Run directly to verify all bins."""
from fractions import Fraction as F
from math import isqrt

# Lower S*V in hundredths, c and lambda in hundredths, t in eighths.
ROWS=((1560,43,57,16),(1742,44,62,16),(1742,43,57,18),
      (1932,44,64,17),(1932,44,62,18),(2100,44,64,18))

def coefficients(c,h):
    return 1600+4*h*(100-c),25*h*h+4*h*c,25*h*h

def verify(row):
    sv,c,lam,h=row
    A,B,T=(F(x,1600) for x in coefficients(c,h))
    t=F(h,8)
    C=F(c,100)
    L=F(lam,100)
    assert A==1+2*t*(1-C) and B==t*t+2*t*C and T==t*t
    assert (1-C)**2*L>=C*C and F(1,2)<=L<=F(16,25)
    assert (F(78,100)+F(7,100)*F(7,27))**2*F(155,100)<1
    for i in range(200,10*lam):
        d=1/(F(sv,100)*(1-F(i+1,1000)*F(5100,4037)))
        for endpoint in (i,i+1):
            x=F(endpoint,1000)
            if d<1 and T*d*d<=x*(1-d)**2:
                lower=x/d+T/(1-d)
            else:
                lower=x+T+2*t*F(isqrt(endpoint*10**15),10**9)
            assert lower>=A*x+B+A*F(155,100)*F(7,100)*(L-x)/(1-L),(row,i)
    print('PASS',row,10*lam-200)

def strengthen(source):
    cpp='const I qhi=' in source
    anchor='E=mu(P,K)-l-mass;\n        if(E<=0)return true;\n        if(p>' if cpp else 'E=mu(P,K)-l-mass\n        if E<=0:return\n        if p>'
    assert source.count(anchor)==1
    code=''
    for row in ROWS:
        verify(row)
        sv,c,lam,h=row
        A,B,T=coefficients(c,h)
        cond=f'U+p+l>={sv*10**7} and B<=5100000000 and alphaMin>=200000000 and rat>=220000000'
        code+=('if('+cond.replace(' and ',' && ')+'){\n' if cpp else 'if '+cond+':\n')
        for name,expr in [('fj','min(frac,70000000)'),
                          ('tj',f'rawScore+md(dd({lam*10**7},U-{lam*10**7}),md(md(fj,fj),1550000000))//2')]:
            if cpp:code+=f'            I {name}='+expr.replace('//','/').replace('min(','min<I>(')+';\n'
            else:code+=f'            {name}={expr}\n'
        expr=f'{A}*tj+{B}*j0-{T}*haz'
        if cpp:
            code+=f'            I net={expr};\n            if(net>0)mass=max(mass,dd(rp+md(B,net/1600)+bonus,B-rp));\n        }}\n        '
        else:
            code+=f'            net={expr}\n            if net>0:mass=max(mass,dd(rp+md(B,net//1600)+bonus,B-rp))\n        '
    return source.replace(anchor,code+anchor)

if __name__=='__main__':
    for row in ROWS:verify(row)
