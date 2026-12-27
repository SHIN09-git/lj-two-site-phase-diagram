"""Predictions for p=8, q=2.5; independent of any finite-cell fit."""
import csv
from math import pi, sqrt, exp, sin, cos, sinh, cosh
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma, kv, zeta
from scipy.optimize import brentq

from strip import model, current, response, target
from bond_rows import AREA, E, Z

p,q = 8.,2.5
tau,d,h,alpha,g,om,edge = model(p,q)
a = tau**(1/(p-q))
beta = current(p,q,0)[-1]
w,amp,T,lo = response(p,q)
li = sqrt(4/(3*alpha))
cz = .75*d*E(q)
fac = 2/AREA
J = target(p,q)[-1]
L = d*tau*pi*gamma(-q/2)/(AREA*2**q*gamma(1+q/2))


def regular_rows(t,terms):
    """Finite fourth coefficients of vertical same-color and longitudinal full rows."""
    n = np.arange(1,terms+1,dtype=float)
    j = np.arange(1,terms+1,dtype=float)

    def row(k,spacing):
        b = 1+k/2
        y = n[:,None]*AREA/spacing
        zero = sqrt(pi)*gamma(b-.5)/(spacing*AREA**(k+1)*gamma(b))
        f = pi*j/y
        nonzero = (4*sqrt(pi)/(spacing**(2*b)*gamma(b))
                   *np.sum((1-2*((n[:,None]*j)%2))*f**(b-.5)*kv(b-.5,2*pi*j*y),axis=1))
        return zero,nonzero
    z3,r3 = row(t,3)
    z1,r1 = row(t,1)
    z2,r2 = row(t+2,1)
    assert abs(z1-(t+2)*AREA**2*z2+t*z1)<1.e-11
    return np.array([z3*zeta(t-3)+n**4@r3,
                     -t*z1*zeta(t-3)+n**4@(r1-(t+2)*(n*AREA)**2*r2)])


def regular(terms=36):
    def same(t):
        return 3**(-t/2)*Z(t/2)
    ht = ((p+2)*h/((p-q)*tau)-d*same(q)/24)/cz
    at = ((p+2)*alpha/((p-q)*tau)+d*(3*q+2)*Z(q/2)/16)/cz
    gt = ((p+3)*g/((p-q)*tau)+3*d*(q+2)*E(q)/(8*a))/cz
    copt = d/8*((3**(1-q/2)-1)*tau*Z(q/2)-(3**(1-p/2)-1)*Z(p/2))
    r = tau*regular_rows(q,terms)-regular_rows(p,terms)
    h4,ell4 = -d*AREA**4*r/np.array([72,24])
    all4 = 3/8*((p+2)*Z(p/2)-(q+2)*tau*Z(q/2))
    same4 = 3/8*((p+2)*same(p)-(q+2)*tau*same(q))

    def pieces(s):
        if s<=edge:
            x = sin(om*s)
            xp,xpp = om*cos(om*s),-om**2*x
            wp = 2*om*amp*cos(2*om*s)+T*li*cosh(li*s)/sinh(li*edge)
            ww = amp*sin(2*om*s)+T*sinh(li*s)/sinh(li*edge)
            wpp = -(2*om)**2*amp*sin(2*om*s)+T*li**2*sinh(li*s)/sinh(li*edge)
        else:
            x,xp,xpp = 1.,0.,0.
            ww = T*exp(-lo*(s-edge))
            wp,wpp = -lo*ww,lo**2*ww
        opt = 2/3+2*x*x/9
        prodp = xp*ww**2+2*x*ww*wp
        prodpp = xpp*ww**2+4*xp*ww*wp+2*x*(wp**2+ww*wpp)
        return [
            -ht*xp*prodp-h4*xpp*prodpp,
            (h*x*x+copt/3)*ww**2*wp**2,
            at/2*wp**2+ell4*wpp**2,
            gt*wp*opt+d/(4*a)*wp*(same4*xp**2/3+(all4-same4)*2*(xp**2+x*xpp)/9),
            -g*opt*ww**2*wp,
            -2*beta*ww**2*opt**2,
        ]

    def integral(i):
        def func(s):
            return pieces(s)[i]
        return 2*fac*(quad(func,0,edge,epsabs=1.e-10,epsrel=1.e-12)[0]
                      +quad(func,edge,np.inf,epsabs=1.e-10,epsrel=1.e-12)[0])
    return np.array([integral(i) for i in range(6)])


def fractional(power=19,res=2048):
    """Padded line Fourier quadrature; the transform of x' is analytic."""
    n = 2**power
    dx = edge/res
    s = np.arange(-n//2,n//2)*dx
    ww = w(s)
    u = np.fft.rfftfreq(n,dx)*2*pi
    uf = dx*np.fft.rfft(np.roll(ww,n//2))
    x = np.sin(np.clip(om*s,-pi/2,pi/2))
    sf = dx*np.fft.rfft(np.roll(x*ww**2,n//2))
    t = u/om
    dft = pi*np.sinc((t-1)/2)/(1+t)
    weight = np.ones(u.size)*2/(n*dx)
    weight[[0,-1]] *= .5
    kh = q/2*L*fac*(weight@(u**q*abs(uf)**2))
    kc = L/18*fac*(weight@(u**(q-1)*dft*(-sf.imag)))
    return np.array([kh,kc])

def integral_transform(lines=4096):
    """Cross-check with elementary exponential integrals and direct spectral quadrature."""
    nodes,weights = np.polynomial.legendre.leggauss(20)
    du = pi/edge
    u = (np.arange(lines)[:,None]+(1+nodes)/2)*du
    weight = np.tile(weights*du/(2*pi),(lines,1))
    # Square substitution in the first interval for the fractional powers.
    v = (1+nodes)/2
    u[0] = du*v*v
    weight[0] *= 2*v
    u = u.ravel()
    weight = weight.ravel()
    x = [(1j*om,-.5j),(-1j*om,.5j)]
    c = T/(2*sinh(li*edge))
    pieces = [(2j*om,-.5j*amp),(-2j*om,.5j*amp),(li,c),(-li,-c)]
    mixed = [(r+s+t,a*b*d) for r,a in x for s,b in pieces for t,d in pieces]

    def sine_transform(items,k):
        total = T**k*np.exp(1j*u*edge)/(k*lo-1j*u)
        for z0,y in items:
            z = z0+1j*u
            total += y*np.expm1(z*edge)/z
        return 2*total.imag
    fw = sine_transform(pieces,1)
    fb = sine_transform(mixed,2)
    dft = pi*np.sinc((u/om-1)/2)/(1+u/om)
    return L*fac*np.array([q/2*(weight@(u**q*fw**2)),
                           (weight@(u**(q-1)*dft*fb))/18])


def forecast(n,k,reg):
    long = k*n**(-.25)
    q2,q4,h2,j1,j3,p2 = reg/n
    coef = [0., 2*J-j1,-J-long-q2-h2-p2,-j3,-q4]
    value = np.polynomial.Polynomial(coef)
    assert max(value.deriv(2)(np.array([0.,1.])))<0 and coef[3]<0 and coef[4]<0
    t = brentq(value.deriv(),0,1)
    return J/(J+long),t,value(t),value(1),J-long


def main():
    reg = regular()
    np.testing.assert_allclose(reg,regular(48),atol=1.e-8,rtol=1.e-11)
    fk = integral_transform()
    np.testing.assert_allclose(fk,integral_transform(2048),atol=1.e-5,rtol=1.e-8)
    np.testing.assert_allclose(fk,fractional(),atol=2.e-5,rtol=2.e-8)
    print("J, K_horizontal, K_vertical",J,*fk)
    print("Q2, Q4, horizontal2, mixed1, mixed3, quartic2",*reg)
    # Data enter only here, after all coefficients have been determined.
    root = Path(__file__).parent
    rows = []
    with (root/"strips.csv").open(encoding="ascii") as f:
        for row in csv.DictReader(f):
            if float(row["q"])!=q:
                continue
            n = int(row["N"])
            lead,t,peak,unit,unit0 = forecast(n,sum(fk),reg)
            comp = float(row["gain"])
            print(n,lead,t,peak,unit,unit-comp)
            if n==24576:
                assert .4324<t<.4334 and 143.30<peak<143.50
            if n==98304:
                assert .5165<t<.517 and 171.12<peak<171.18
            rows.append([n,*[f"{x:.12g}" for x in [lead,t,peak,unit0,unit,comp,unit-comp]]])
    assert len(rows)==5
    with (root/"forecasts.csv").open("w",encoding="ascii",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["N","t_long_only","t_corrected","peak_corrected","gain1_long_only",
                         "gain1_corrected","gain1_strip_retained","signed_difference"])
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
