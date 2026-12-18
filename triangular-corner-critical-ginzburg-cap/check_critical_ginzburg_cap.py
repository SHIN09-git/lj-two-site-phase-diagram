from fractions import Fraction as F
from math import log,sqrt
for x in [F(-2,3),F(-1,7),F(0),F(4,7)]:
    for y in [F(0),F(1,3),F(2,3)]:
        A=F(2)
        g=max((x+A)**2+y*y,(x-A)**2+y*y)
        assert g>=x*x+y*y+A*A
        assert (g==A*A)==(x==0 and y==0)
for beta in [F(2,3),F(4,5),F(17,20)]:
    sigma=(1-beta)/2
    assert 0<sigma<1-beta<2*(1-beta)-sigma
    for N in [128,2**12,2**25]:
        T=N**float(sigma)
        eps=1/(N*N*log(N)**2)
        tilt=T/(100*N*N)
        assert abs(2*tilt/(T/(N*N))-.02)<1e-13
        assert eps*N*N*log(N)*(tilt*N*N)<T
print("12 exact critical-cap geometries and 9 power/tilt comparisons")
