from fractions import Fraction as F
from math import sqrt
for L in [5,8,12,30]:
    delta=F(1,2*L)
    eta=F(1,10)
    for first_split in range(1,L):
        distance=1-F(first_split,L)
        variance=F(L-first_split,L)*(1-eta)
        assert variance<min(distance,1-delta)
    assert 0<2*(L-1)/L*sqrt(1-eta)<2
for q in [F(21,10),F(7,3),F(4),F(6)]:
    gap=(F(2)/q+1)/2
    delta=F(1,20)
    assert q*gap>2>2*(1-delta)
    for beta in [F(3,4),F(9,10),F(19,20)]:
        assert (1-beta)>0 and 2*(1-beta)>0
        for L in [3,8,24]:
            b=(10**L)**float(beta)
            err=b**(-2*float(delta))
            assert 0<err<1
print("51 exact tree splits, 12 gap-mass checks, 36 endpoint scale probes")
