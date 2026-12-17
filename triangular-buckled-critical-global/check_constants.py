from fractions import Fraction as F
from math import comb
b=[F(1)]
for n in range(1,13):
    b.append(-sum(F(comb(n+1,j))*b[j] for j in range(n))/F(n+1))
assert [b[i] for i in (2,4,6,8,10,12)]==[F(1,6),-F(1,30),F(1,42),-F(1,30),F(5,66),-F(691,2730)]
j=F(97,100)
a=F(1,96)+ (3*j-F(4,3))/64-F(11,432)/(j*j)
c=-F(27,96)+2*j/64-F(110,432)/(j*j)
assert a>0 and 120*a+c>0
assert F(8,3)-F(610,1000)*F(4,3)-F(4,3)**2/j>0
assert F(558,1000)*j-F(1996,1000)*F(263,1000)>0
assert 2*F(1,3)**65/(65*(1-F(1,9)))<F(1,10**28)
print("Bernoulli coefficients, large-p linear margin, monotone-root and log tails exact")
