from fractions import Fraction as R
K=R(91,20)
t=R(9,40)
assert 1+t+t*t/2+t**3/6 > R(5,4) > (1+K)*t
# Above 9/20 the bound follows directly from t.
for i in range(225,450):
    t=R(i,1000)
    T=t+R(1,1000)
    c=1-R(5,4)/((1+K)*T)
    if c>0:
        assert t+t*t/(2*c)>R(9,20)
Q=R(16,25)
assert (1-Q)*R(5,4)/(K*Q**2)>R(49,100)**2
assert (R(9,20)+1-Q)/(K*Q)>R(52,100)**2
print('PASS 225 intervals and both radical bounds')

Q1=R(37,50)
b=(R(9,20)+1-Q1)/(K*Q1)
assert 0<b<1
assert 4*(1+b)*(1-Q1)*R(5,4)>K*Q1**2*(1-b)**2
print('PASS arbitrary bypass Q1 > 37/50')
