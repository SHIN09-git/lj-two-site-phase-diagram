from fractions import Fraction as Q
from math import comb
moment=lambda k: Q(comb(2*k,k),4**k)
assert moment(2)==Q(3,8) and moment(3)==Q(5,16)
for m in range(3,70):
    assert m*(m+2)*(3*moment(2)-(m+4)*moment(3)) == -Q(m*(m+2)*(5*m+2),16)
D={d:Q(1,2) for d in (-2,-1,1,2)}
assert sum(a*b*D.get(-i-j,0) for i,a in D.items() for j,b in D.items())==Q(3,4)
for den in range(1,12):
    for p in range(3*den+1,9*den):
        q=Q(p,den); beta=min(q-3,1)/2
        assert 0<beta<1 and beta<q-3
print("Angular cubic, skew periodic strain, and finite-size amplitude scaling: exact")
