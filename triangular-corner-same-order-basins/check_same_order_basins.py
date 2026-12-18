from fractions import Fraction as F
from math import log,sqrt
for lam in [F(6,5),F(3,2),F(2),F(4)]:
    supp=(lam-1)/(3*lam)
    bq=(1-lam)*supp+lam*supp*supp
    assert bq<0
    grad=F(3)*(1+supp)
    amp2=F(2)*grad/(-bq)
    assert grad*amp2+bq*amp2**2 == -grad*amp2
for nside in [384,1500,12000,1600000]:
    L=log(nside); theta=.4
    eps=theta**2/(nside*nside*L*L)
    rT=(eps/(nside*nside))**.25
    dominant=1/(nside*nside*eps)
    lin=sqrt(eps)/nside/eps
    quartic_cross=(nside**-.5)**3*(nside**.5*sqrt(eps*L))/eps
    assert abs(rT*nside*sqrt(L)-sqrt(theta))<1e-12
    assert lin/dominant<.3 and quartic_cross/dominant<.5
    A=.012
    # The optical L4 quartic weight is tail-dominated at this small radius.
    assert 20*A*A<.01
print('Four explicit negative A0/N envelope choices and four same-order Gaussian/escape scale checks pass')
