from fractions import Fraction as F
from math import comb
# Formal d/dr(x^p e^(j)(x))=-p*x^(p+1)e^(j)-x^(p+2)e^(j+1), x=r^-1.
def dr(poly):
    acc={}
    for (p,j),a in poly.items():
        for key,v in [((p+1,j),-p*a),((p+2,j+1),-a)]:
            acc[key]=acc.get(key,0)+v
    return acc
D=dr({(6,0):1}); E=dr(D)
assert E=={(8,0):42,(9,1):14,(10,2):1}
assert sum(abs(x) for x in D.values())==7
assert sum(abs(x) for x in E.values())==57
tail=1+F(1,3**3)+F(1,4**3)+F(4,3)**3*(F(1,3**5)+F(1,4*3**4))
assert tail<2 and 57*tail<2**9
assert F(1,2**27)+F(1,2**21)+F(1,2**29)<F(1,2**17)
for n in [2,7,13]:
    for x in [F(1,9),F(1,2),F(4,5)]:
        ps=[comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)]
        assert sum(ps)==1 and sum(p*F(j,n) for j,p in enumerate(ps))==x
        assert sum(p*(F(j,n)-x)**2 for j,p in enumerate(ps))==x*(1-x)/n
print('Integer-power chain rule, all-wavevector margin, and rational Bernstein identities pass')
