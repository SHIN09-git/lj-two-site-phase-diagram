from fractions import Fraction as Q
Aa,B,Ba,C,alpha_a=Q(1,2),Q(1,8),-Q(1,8),-Q(1,48),-Q(9,8)
v=(-Q(7,8)*Aa, -B/Aa*alpha_a,-Q(3,4)*Aa/B*Ba,Q(11,24)*C*(Aa/B)**2)
assert v==(-Q(7,16),Q(9,32),Q(3,8),-Q(11,72))
assert sum(v)==Q(19,288)
print("Critical-line radial-longitudinal scaled coefficient limit = 19/288")

from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triangular-heat-ratio'))
from heat_endpoints import elo
assert Q(7)*sum(Q(factorial(7),factorial(n))*54**n for n in range(8))/elo(54)+Q(4*16*108)/elo(61)<Q(5,10**11)
print("Extended Ewald tail < 5e-11 by rational interval")
