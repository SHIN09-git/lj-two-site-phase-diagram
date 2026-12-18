from fractions import Fraction as F
from math import sqrt,log
for a in [F(1,10),F(2,5),F(3,4),F(99,100)]:
    A=2*a
    for x,y in [(F(1,20),F(0)),(F(0),F(1,20)),(F(-1,7),F(2,5))]:
        near=max((x+A)**2+y*y,(x-A)**2+y*y)
        assert near>=A*A+x*x+y*y>A*A
    for d in [F(1,100),F(1,1000)]:
        b=a-d
        assert 0<b<a<1
        p0=2*(1-a); pn=2*(1-b)
        assert pn-p0==2*d>0
        for N in [256,4096,2**20]:
            B=N**float(pn);L=log(N)
            T=B/sqrt(L)
            assert T*L<B*L<T*L*L
print("12 geometric margins, 8 genuine stretched exponent gaps, 24 regression/remaining-noise scales")
