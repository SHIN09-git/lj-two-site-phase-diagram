from fractions import Fraction as F
from itertools import product
from math import sqrt,pi
import mpmath as mp
mp.mp.dps=35

n=0
for C,CZ in [(F(1),F(1)),(F(1),F(7)),(F(8),F(1)),(F(3),F(2)),(F(1),F(100))]:
    r=(CZ-C)/(2*C+CZ)
    for q in product([F(i,5) for i in range(-5,6)],repeat=3):
        a,t,b=sorted(q);v=a+b;y=t+r*v
        Z=sum(q)/3;w2=sum(x*x for x in q)/3-Z*Z
        assert 9*w2<=6+2*y*y
        # Potential clipped out of [-B,B] gives no derivative.
        if abs(y)<=1:assert F(8,9)-w2>=F(2,9)*(1-y*y)
        n+=1
    B=mp.mpf('1.4');c=mp.mpf('.8');g=mp.mpf(float((CZ+2*C)/18))
    exact=mp.pi*B*B*mp.sqrt(c*float(CZ+2*C))/9
    quad=2*mp.sqrt(g)*mp.quad(lambda t:mp.sqrt(2*c*(B*B-t*t)/9),[-B,0,B])
    assert abs(exact-quad)<mp.mpf('1e-15')
assert 2*sqrt(pi*sqrt(3)/4)>2
for q in product((-1,1),repeat=3):
    Z=F(sum(q),3)
    w2=F(1)-Z*Z
    if abs(Z)==F(1,3):assert w2==F(8,9)
    else:assert w2==0
print(n,"exact median calibration tests, five wall quadratures, eight wells and torus comparison")
