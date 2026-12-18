from fractions import Fraction as F
from math import log,pi,sqrt
for lam in [F(6,5),F(3,2),F(2),F(9)]:
    frac=(lam-1)/(3*lam)
    # A piecewise constant R=1 on frac; sufficiently close smooth
    # periodic approximation has the same strict sign.
    relaxed=(1-lam)*frac+lam*frac*frac
    assert relaxed<0 and relaxed==(F(2,3))*(1-lam)*frac
for k in [12,30,100,400,2100]:
    N=3*k**5; M=3*k**3;n=N*N
    h=F(1,k*k)
    eps=1/(n*log(N)**2)
    assert N%M==0 and M%3==0 and M*h*h==F(3,k)
    assert eps>0 and float(n*h**4/eps)/(n*log(k))>k
    rad=F(1,k**3)
    grad=N*F(1,k)
    assert grad*rad/(n*h**4)==F(1,3*k)
    assert F(1)/(n*h**4)==F(1,9*k*k)
print('Four negative relaxed-quartic choices and five exact microscopic escape/volume scales pass')
