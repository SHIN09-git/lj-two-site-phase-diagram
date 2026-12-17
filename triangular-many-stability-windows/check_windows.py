from fractions import Fraction as F
from math import factorial,comb
# ln2 in (.69,.70), certified via 2 atanh(1/3).
n=16
l=sum((F(2,(2*k+1)*3**(2*k+1)) for k in range(n)), F(0))
e=F(2,(2*n+1)*3**(2*n+1)) * F(9,8)
assert F(69,100)<l<l+e<F(70,100)
tlo=4*l; thi=4*(l+e)
def tail(power,A):
    # j>=2, exponent A*(3j^2/4-1), here all integer for A multiple of 4.
    term=lambda j:F(j**power,2**(A*(3*j*j-4)//4))
    k=10; r=F((k+2)**power,(k+1)**power)*F(1,2**(3*A*(2*k+3)//4))
    assert 0<r<1
    return sum((term(j) for j in range(2,k+1)),F(0))+term(k+1)/(1-r)
assert tail(5,4)<F(126,1000)
assert 1-F(1,2)*(1+tail(3,32))>F(49,100)
assert F(1,2)*tlo+F(1,2)-F(3,2)*thi*tail(5,4)>1
assert 2*tlo*F(1,16)*F(49,100)>F(1,16)
assert 1+tail(5,128)<2
assert (2*tlo-1-F(1,2**85)*6*8*thi*2)*(2*tlo)*F(1,2**16)>F(1,2**17)
for k,v in [(3,32),(5,652)]:
    assert 2*sum(comb(k,j)*factorial(j) for j in range(k+1))==v
assert (2**24+1)*(64*32+4096*652)<2**50
rho=F(12**5,4*11**5)
assert rho<1 and sum((F(j**5,4**j) for j in range(1,11)),F(0))+F(11**5,4**11)/(1-rho)<2**8
assert (2**24+1)*4096*(2**8+1)<2**50
assert 2**50*F(1,2**80)/(1-F(1,2**80))<F(1,2**29)
assert 3*(2**40)**2 > 51+40+30
assert 2*F(1,2**29)+F(1,2**88)<F(1,2**17)
assert 156*F(4,3)**6*(1+F(1,10))+42*F(4,3)**3*(1+F(1,4))<2**12
print('Two Gaussian endpoint margins and all-scale geometric perturbation bounds certify arbitrary N')
