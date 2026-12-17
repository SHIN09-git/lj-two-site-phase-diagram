from fractions import Fraction as F
from random import Random
rng=Random(31)
for _ in range(100):
    c=sorted(F(rng.randrange(0,100),100) for _ in range(6))
    b=[t*t+t*t*t for t in c]
    cov=6*sum(x*y for x,y in zip(c,b))-sum(c)*sum(b)
    assert 2*cov==sum((x-y)*(a-d) for x,a in zip(c,b) for y,d in zip(c,b))
    assert cov>=0
assert F(1,24)-F(1,720)>F(1,256)
assert (F(1,24)-F(1,720))/9>F(1,256)
assert F(1,2)-F(2,9)>F(1,256)
print("Orbit monotone covariance and elementary cosine remainder margins exact")
