from fractions import Fraction as F
from math import log
# gamma = L^(-1/4). Three powers from Young never eat the L^-2
# hard regular quartic suppression. Optical has bounded unweighted
# fourth exponent, so gamma ->0 suffices once the correct L4 LS is used.
eta=F(1,4)
assert -2+3*eta==-F(5,4) and -2+eta==-F(7,4)
for A in [.2,1,4,10,25]:
 for b in [4,12,50]:
    L=200*b*log(b+A+4)
    gamma=L**(-float(eta))
    assert log(A*A)-float(eta)*log(L)<log(A*A)
    assert -L+(2*b+float(3*eta))*log(L)+log(A*A)<-10
    assert (log(L)**2)*L**(-float(F(5,4)))<.1
for a in range(-7,8):
 for b in range(-7,8):
    for c in range(-7,8):
        # Triple P1 barycentric quadrature as exact multinomial integral;
        # positive elemental L4 norm in nonzero nodal values.
        from math import factorial
        value=F(0)
        for i in range(5):
            for j in range(5-i):
                k=4-i-j
                value+=F(factorial(4),factorial(i)*factorial(j)*factorial(k))*a**i*b**j*c**k*F(factorial(i)*factorial(j)*factorial(k),factorial(6))
        assert (value>0)==bool(a or b or c)
print('Fifteen marginal cutoff regimes and 3375 exact elemental L4 checks pass')
