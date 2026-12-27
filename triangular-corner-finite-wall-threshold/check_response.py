"""Two independent numerical controls. No symbolic wall solution in the FEM solver."""
from math import exp, sin, cos, pi, sinh, cosh, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solveh_banded
from scipy.optimize import brentq
from wall_examples import CASES


def fem(row, n):
    """Continuous piecewise linear displacements. Truncate at 18 decay lengths."""
    h, alpha, g = row["h"], row["alpha"], row["g"]
    om = sqrt(2/(9*h))
    a = pi/(2*om)
    wout = 18*sqrt(alpha/(16/9))
    z = np.r_[np.linspace(0,a,n+1), a+np.linspace(0,wout,2*n+1)[1:]]
    dx = np.diff(z)
    k = np.where(z[1:] <= a, 2/3, 8/9)
    diag = alpha/dx+2*k*dx/3
    off = -alpha/dx+k*dx/3
    # Exact load from the integral of v over each element.
    x = np.minimum(z,a)
    primitive = (x+np.sin(2*om*x)/(2*om))/9
    mean = np.diff(primitive)/dx
    rhs = g*(mean[:-1]-mean[1:])
    band = np.array([diag[1:]+diag[:-1], np.r_[off[1:-1],0.]])
    u = solveh_banded(band, rhs, lower=True)
    return u@rhs  # half-line times two, and extremal value has a factor 1/2


def trial(row, eps):
    """Evaluate a feasible periodic trial directly in the original nonlinear integrals."""
    h, alpha, g, beta, c = (row[t] for t in ("h","alpha","g","beta","optical"))
    om = sqrt(2/(9*h))
    a, end = pi/(2*om), sqrt(3)/(8*eps)
    li, lo = sqrt(4/(3*alpha)), sqrt(16/(9*alpha))
    p = g*2*om/9/(4*alpha*om**2+4/3)
    q = 2*om*p/(li*cosh(li*a)+lo*sinh(li*a))
    boundary = q*sinh(li*a)
    assert end > a

    def displacement(s):
        if s <= a:
            return p*sin(2*om*s)+q*sinh(li*s), 2*om*p*cos(2*om*s)+q*li*cosh(li*s)
        # Continuous, zero at the center of each plateau for exact patching.
        scale = boundary/(1-exp(-2*lo*(end-a)))
        e1, e2 = exp(-lo*(s-a)), exp(-lo*(2*end-a-s))
        return scale*(e1-e2), -lo*scale*(e1+e2)

    cut = brentq(lambda s: cos(om*s)-eps*abs(displacement(s)[0]), 0, a)
    assert 0 < cut < a

    def integrand(s):
        # Subtract the bare unperturbed wall energy before division by eps^2.
        w, wp = displacement(s)
        width = cos(om*s) if s < a else 0.
        v = (2/9)*width**2
        b = sqrt(1-eps**2*w*w)
        bp = -eps**2*w*wp/b
        active = min(sin(om*min(s,a)), b)
        assert active <= b
        clipped = s > cut
        extra = 2*w*w/3
        grad = c*bp**2/(3*eps**2)
        if clipped:
            extra += (2/9)*(w*w-(width/eps)**2)
            grad += h*(bp**2-(om*width)**2)/eps**2
        V = v+eps**2*extra
        return grad+extra+alpha/2*wp**2-g*V*wp+beta*(V**2-16*V/9)

    knots = sorted(set([0.,cut,a,end]+[min(end, a+i/lo) for i in [1,4,10,20,40]]))
    return 8/sqrt(3)*sum(quad(integrand, x,y, epsabs=1.e-10, epsrel=1.e-11)[0]
                         for x,y in zip(knots,knots[1:]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for name, row in CASES.items():
        print(name, "FEM error in single-wall gain")
        error = [row["gain"]-fem(row,n) for n in [32,128,512,2048]]
        print(*(f"{x:.8g}" for x in error))
        assert all(0 < x < y/10 for y,x in zip(error,error[1:]))
        print("Full trial coefficient minus limiting coefficient")
        delta = [trial(row,1/n)-row["full"] for n in [128,512,2048,8192]]
        print(*(f"{x:.8g}" for x in delta))
        assert abs(delta[-1]) < abs(delta[0])/25
        assert abs(delta[-1]) < abs(row["full"])*1.e-5
