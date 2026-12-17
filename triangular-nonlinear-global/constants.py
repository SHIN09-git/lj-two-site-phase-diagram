"""Exact quadrature tail and transcendental constant checks."""
from fractions import Fraction as F
from math import factorial, nextafter, inf
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triangular-heat-ratio'))
from heat_endpoints import atan_b, elo
a,b=atan_b(F(1,5)); c,d=atan_b(F(1,239))
base=3.141592653589793
assert F(nextafter(base,-inf))<16*a-4*d<16*b-4*c<F(nextafter(base,inf))
base=1.0986122886681098
S=sum(F(2,2**(2*j+1)*(2*j+1)) for j in range(64))
assert F(nextafter(base,-inf))<S<S+F(2,2**129*129)/F(3,4)<F(nextafter(base,inf))
assert elo(4)>54
assert F(3,2)/elo(2)<F(1,2)
assert F(24)/elo(108)<1
assert F(10,9)/elo(10)<F(1,2)
assert F(7)*sum(F(factorial(6),factorial(j))*54**j for j in range(7))/elo(54)+F(4*16*108)/elo(61)<F(2,10**12)
assert elo(F(745,8))**8>2**1074
print("pi, log 3 and truncated Ewald tails: exact bounds pass")
jmin,jmax=F(970,1000),F(4,3)
h2,j2,h1max,h1min=F(558,1000),F(263,1000),F(1996,1000),F(182,100)
assert h2*jmin>h1max*j2
assert h2*jmin>j2*jmax/jmin
assert h1min>(2-jmin/jmax)*jmax/jmin
assert h1min*jmin>jmax
assert 3-F(20)*F(88,1000)/2>2
assert 1+4*F(101,10000)<jmax
