"""Algebra and independent one-dimensional checks for the finite threshold."""
from fractions import Fraction as F
from itertools import product
from math import prod
import mpmath as mp

mp.mp.dps = 45


def variance(q):
    return sum(x*x for x in q)/3-(sum(q)/3)**2


def pointwise():
    total = 0
    for q in product([F(j,5) for j in range(-5,6)], repeat=3):
        z = sum(q)/3
        v = F(8,9)-variance(q)
        # Expectation over the two non-well vertices. All other terms vanish.
        ev = F(8,9)*sum(prod((1+d*x)/2 for x in q) for d in [-1,1])
        assert v == ev+F(2,9)*sum(1-x*x for x in q)
        for r in [F(-499,1000), F(-1,5), F(0), F(2,5), F(999,1000)]:
            a, b, c = sorted(q)
            y = b+r*(a+c)
            x = min(F(1), max(F(-1), y))
            assert v >= F(2,9)*(1-x*x)
            if abs(x) < 1 and v == F(2,9)*(1-x*x):
                assert a == -1 and c == 1
            for s in ([1,-1] if x == 0 else [1 if x > 0 else -1]):
                assert abs(z-F(s,3)) <= 6*v
            total += 1
    print("Rational sign, variance and median checks:", total)


def test_case(bcap, cz, c, beta, g, alpha):
    B, cz, c, beta, g, alpha = map(mp.mpf, (bcap, cz, c, beta, g, alpha))
    area = mp.sqrt(3)/2
    h, r2 = (cz+2*c)/18, 8*B**2/9
    sigma = mp.pi*B**2*mp.sqrt(cz+2*c)/9
    cap = 1+2*mp.sqrt(2)*sigma/area
    k, K = B/9, 8*B/9
    c0 = 4*mp.sqrt(h)/area*3*mp.pi
    c1 = 16*mp.sqrt(h*K)/(3*area)
    lower, upper = beta-g*g/(2*alpha), beta
    eps = min(B**2/(360*cap), 1/(40*(c0+c1*mp.sqrt(B)/k)),
              1/mp.sqrt(1+4*r2*(abs(beta)+abs(lower)+abs(upper))))
    assert mp.mpf("0.5")-18*cap*eps/B**2 >= mp.mpf(".45")-mp.mpf("1e-40")
    assert (c0+c1*mp.sqrt(B)/k)*eps <= mp.mpf(".025")+mp.mpf("1e-40")
    print("B, C_Z, C, epsilon <=", bcap, cz, c, mp.nstr(eps, 10))

    def compare(b):
        for u in [0, r2]:
            assert 1+eps**2*(2*b*u-2*beta*r2) >= mp.mpf(".5")
            assert 1+eps**2*(b*u-2*beta*r2) <= 2

        def v(phi):
            return 2*B**2/9*mp.cos(phi)**2

        def factor(phi):
            return mp.sqrt(1+eps**2*(b*v(phi)-2*beta*r2))

        def primitive(phi):
            return 3*eps*mp.sqrt(h/2)/factor(phi)  # dz/dphi, x=B sin(phi)

        def density(phi):
            grad = B*mp.cos(phi)/primitive(phi)
            return (h*grad**2+v(phi)*factor(phi)**2/eps**2)*primitive(phi)

        interval = [-mp.pi/2, 0, mp.pi/2]
        width = mp.quad(primitive, interval)
        cost = mp.quad(density, interval)*eps
        assert 2*width < area
        direct = 2*mp.sqrt(h)*mp.quad(
            lambda x: mp.sqrt((2*(B**2-x**2)/9)*
                              (1+eps**2*(b*2*(B**2-x**2)/9-2*beta*r2))), [-B,0,B])
        assert abs(cost-direct) < mp.mpf("1e-35")
        # Average v under the semicircle measure sqrt(v) dx is B^2/6.
        linear = sigma*(1+eps**2*(b*B**2/6-2*beta*r2)/2)
        zmax = eps**2*(abs(b)+2*abs(beta))*r2
        assert abs(cost-linear) <= sigma*zmax**2+mp.mpf("1e-38")
        return cost

    lo, hi = compare(lower), compare(upper)
    assert lo <= hi
    if g == 0:
        assert hi == lo
    else:
        assert hi > lo
    print("Tension bracket", mp.nstr(lo, 16), mp.nstr(hi, 16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    pointwise()
    test_case("1.4", 1, 2, 1, 4, 2)
    test_case(1, 100, 1, -3, 0, 1)
    test_case(1, 1, 60, 2, -2, 3)
