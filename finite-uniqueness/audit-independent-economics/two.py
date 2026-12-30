from fractions import Fraction as F
l,h=F(0),F(1)
for _ in range(80):
 z=(l+h)/2
 assert 2*z*z+z**3+z**4+z**5-1==(1+z)**2*(z**3-z**2+2*z-1)
 if 2*z*z+z**3+z**4+z**5<1:l=z
 else:h=z
lo=(1+2*l**3+l**4)/(h*h*(1-l*l))
hi=(1+2*h**3+h**4)/(l*l*(1-h*h))
print(l,h,float(lo/(1+lo)),float(hi/(1+hi)))
assert F(870617684106224,10**15)<lo/(1+lo)<hi/(1+hi)<F(870617684106225,10**15)
