from fractions import Fraction as F
from math import log

checks=0
for ratio in [F(1,8),F(1,3),F(1,2),F(3,4),F(9,10)]:
    for gap in [F(1,50),F(1,100),F(1,1000)]:
        a,b=ratio-gap,ratio+gap
        d=gap/3
        assert 0<a<ratio-d<ratio+d<b<1
        # Normalized by A_*=2Θ sqrt(Bmax).
        assert 2*(ratio-d)**2/a>2*a
        sigma=1-b
        assert 0<sigma<2*(1-b)
        target=2*(1-ratio)
        assert 2*(1-b)<target<2*(1-a)
        checks+=1
for N in [256,4096,65536,2**22]:
    b=N**.7
    d=int(N**.25)
    eps=1/(N*N*log(N)**2)
    rad=1/(N*(eps*d)**.5*b)
    assert abs(rad-(log(N)/(b*d**.5)))<1e-12
    assert N**.6>d
print(checks,"exact exponent brackets and 4 low-rank regression scales")
