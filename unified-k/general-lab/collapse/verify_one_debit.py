from fractions import Fraction as F
T, S = F(448146,100000), F(45436,10000)
floor = (1-T/S)**2/(8*T*(T+1)**6)
if floor <= F(19,10**11):
    raise ArithmeticError(floor)
print('PASS single inactive debit', floor)
