from fractions import Fraction as F
r=(F(1,8)+F(1,48)+F(1,384))/(F(91,20)-F(1,2))
a=F(1,2)+F(3,2)*r
D=F(1,25)+1+a/2-a/F(14,25)
assert D>0 and r*a/D>F(3,50)
assert F(3,22)*F(3,2)<F(37,50)
for i in range(1,101):
    tau=1+F(i,200)
    k=tau/(2*tau-1)
    assert 0<k<1
    for j in range(1,101):
        v=F(j,101)
        assert k*(1-k)*(tau-v*k)/((1-v*k)*(tau-k)**2)>=k*(1-k)*tau/(tau-k)**2==1/(4*(tau-1))>=F(1,2)
print('PASS endpoints and 10000 adaptive quotients')
assert F(3,10)*(1+F(3,22)*F(3,2)/F(37,50))<F(1,2)
assert F(3,2)*(F(3,22)+F(14,25)-F(37,50)*F(3,10))<F(37,50)
