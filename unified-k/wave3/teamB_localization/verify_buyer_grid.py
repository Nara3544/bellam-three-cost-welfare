"""Rational checks for BUYER_GRID, including a buyer-mass enclosure."""
from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
H,U=q('2.11983'),q('2.11984')
w,v=q('.13473'),q('.13474')
g=q('.801504')
b,B=w/(U-w),v/(H-v)
p,P=(H-1)/(H-w),(U-1)/(U-v)
def loglo(x):
    r=(x-1)/(x+1)
    return 2*sum(r**j/j for j in range(1,16,2))
l=loglo(1/P)
r=(1-p)/(1+p)
L=loglo(1/p)+2*r**17/(17*(1-r*r))
def expminus(x,n):
    z=d=F(1)
    for i in range(1,n+1):
        d*=-x/i
        z+=d
    return z
def down(x):return F(int(x*10**10),10**10)
assert 0<l<L<1
n=1024
lo=hi=F(0)
for i in range(n):
    x=F(i+1,n)*L
    y=F(i,n)*l
    lo+=down(expminus(x,9)/(B+x))
    hi+=down(expminus(y,10)/(b+y))+F(1,10**10)
s,S=1+b+l,1+B+L
W=expminus(L,9)+s*l*lo/n
V=expminus(l,10)+S*L*hi/n
assert W>1 and S<2 and H>2
D=(H+(W-1)*(H-(U-1)*S))/g
assert H>(U-1)*S
phi=(U-w)*(S-b*W-1)
assert phi>0
def root(x):return F(isqrt(int(x*10**20)),10**10)
eps=F(1,10**10)
N=58000
a=(root(U-w)+eps-root(H-1))/N
T=2*a*(root(U-1)+eps)+a*a
width=2*a*(root(U-w)+eps)+a*a
assert width/(H-1)<F(1,50000)
scale=1+F(1,50000)
low=(1-root(p))*(F(1,5)*(V-1)+g*(phi+width*(V-1))/(1-v))
err=T*scale*(1+low)/D
assert err<F(12,100000)*(1-g)*(1-g-err)
print('PASS buyer grid',N, 'W bounds',int(W*1000),int(V*1000)+1,'in thousandths')
