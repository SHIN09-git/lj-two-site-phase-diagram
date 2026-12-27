"""Independent row sum for the translation-averaged trial, B=1 (floating point)."""
import csv
from math import exp, expm1, factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma, kv, zeta

AREA = sqrt(3)/2
CASES = [(8,2.5),(8,3),(8,3.5),(10,4),(12,6)]


def Z(s):
    return 6*zeta(s,1)*3.**(-s)*(zeta(s,1/3)-zeta(s,2/3))


def S(t):
    return 3.**(-t/2)*Z(t/2)


def E(t):
    return (1-3.**(-1-t/2))*Z(1+t/2)


def moment(om, y):
    """Moment of the squared Fourier transform of the half cosine."""
    def core(t):
        return t**y*(pi/2*np.sinc((t-1)/2)/(1+t))**2
    def tail(t):
        return 0.5*t**y/(1-t*t)**2
    val = quad(core, 0, 2, epsabs=2.e-12, epsrel=2.e-12)[0]
    val += quad(tail, 2, np.inf, epsabs=2.e-12, epsrel=2.e-12)[0]
    val += quad(tail, 2, np.inf, weight="cos",wvar=pi,epsabs=2.e-12)[0]
    return 4*om**(1+y)*val/pi


def parameters(p,q):
    tau = E(p)/E(q)
    power = (p+2)/(p-q)
    dz = p*tau**(-power)
    cz = 0.75*dz*E(q)
    h = dz*(tau*S(q)-S(p))/24
    om = sqrt(2/(9*h))
    assert (3*p+2)*Z(p/2) > (3*q+2)*tau*Z(q/2)
    return tau,power,dz,cz,h,om


def theory(p,q):
    tau,power,dz,cz,h,om = parameters(p,q)
    i0 = pi*om/2
    if q < 4:
        coef = dz*tau/AREA*pi*gamma(-q/2)/(2**q*gamma(1+q/2))
        return coef*moment(om,q-2)/(9*AREA)
    if q == 4:
        return dz*tau*pi/(32*AREA)*i0*om**2/(9*AREA)
    ht = (power*h/tau-dz*S(q)/24)/cz
    h4 = -dz*(tau*S(q-2)-S(p-2))/384
    assert h4*om**2 < -1/24 and ht < 4/108
    return -2*i0*(ht+h4*om**2)/AREA


def row_constant(t):
    x = (t+2)/2
    return sqrt(pi)*gamma(x-.5)/(3*AREA**(t+1)*gamma(x))


def bessel_correction(t, n, terms=36):
    """Nonzero tangential reciprocal modes for row n."""
    x = (t+2)/2
    a = n[:,None]*AREA/3
    j = np.arange(1,terms+1)[None,:]
    sign = 1-2*((n[:,None]*j) % 2)
    out = sign*(pi*j/a)**(x-.5)*kv(x-.5,2*pi*a*j)
    return 4*3.**(-2*x)*sqrt(pi)/gamma(x)*out.sum(axis=1)


def shift_difference(n,N,k):
    """F(d)=integral of squared difference, and its cancellation-free remainder."""
    distance = n*AREA/N
    z = np.minimum(n,N-n)*AREA/N
    w = AREA/2-z
    assert k*AREA/2 > pi

    def part(x):
        y = np.minimum(x,pi)
        return pi-(pi-y)*np.cos(y)+2*y-3*np.sin(y)+4*np.maximum(0.,x-pi)

    value = 2/k*part(k*z)
    mask = k*w < pi
    value[mask] -= 2/k*(part(k*w[mask])-4*k*w[mask]+pi)
    rem = value-pi*k*distance**2
    near = (k*distance < .25) & (k*w >= pi)
    x = k*distance[near]
    rem[near] = 2/k*sum((-1.)**j*x**(2*j)/float(factorial(2*j))
                       *(-pi+x*(1-3/(2*j+1))) for j in range(2,10))
    return value,rem


def series(t,n,N,k,value,rem,terms=36):
    # The zero tangential mode is a power law. Fold only the periodic part
    # of the infinite tail and sum its unwrapped quadratic part separately.
    main = n**(-t-1)@rem
    tail = N**(-t-1)*(zeta(t+1,1+n/N)@value)
    tail -= pi*k*(AREA/N)**2*zeta(t-1,N+1)
    rest = bessel_correction(t,n[:terms],terms)@rem[:terms]
    return row_constant(t)*(main+tail)+rest


def measured(p,q,N,terms=36):
    tau,power,dz,cz,h,om = parameters(p,q)
    M = sqrt(N)
    delta = M/N
    s = brentq(lambda t: exp(power*t)*(-expm1(-t))*cz*tau-delta**2,0,0.5,xtol=1.e-18)
    current = tau*exp(-s)
    dn = dz*exp(power*s)
    dh = dz/24*(tau*S(q)*expm1((power-1)*s)-S(p)*expm1(power*s))
    k = om*M
    n = np.arange(1,N+1,dtype=float)
    value,rem = shift_difference(n,N,k)
    total = current*series(q,n,N,k,value,rem,terms)-series(p,n,N,k,value,rem,terms)
    shift = 2*M/AREA*(pi*om/2)*dh + dn*N*N/(6*AREA)*total
    rate = delta**min(2,q-2)
    if q == 4:
        rate *= log(1/delta)
    return -shift/(M*rate)


def controls():
    assert abs(moment(1,0)-pi/2) < 1.e-10
    assert abs(moment(1,2)-pi/2) < 1.e-10
    n = np.arange(1,11)
    j = np.arange(-2000,2001)
    for t in [2.5,3,4,6,8,12]:
        sums = row_constant(t)*n**(-t-1.)+bessel_correction(t,n)
        direct = np.array([((3*j+1.5*r)**2+(AREA*r)**2)**(-1-t/2)
                           for r in n]).sum(axis=1)
        np.testing.assert_allclose(sums,direct,rtol=1.e-8,atol=1.e-11)
    # Independent direct integration of squared translated differences.
    N = 1536
    k = 1.1*sqrt(N)
    n = np.array([1,11,50,200,701,768,982,1536])
    exact,rem = shift_difference(n,N,k)
    y = np.arange(4*N)*AREA/(4*N)
    x = np.sin(np.clip(k*(np.minimum(y,AREA-y)-AREA/4),-pi/2,pi/2))
    sampled = np.array([AREA*np.mean((x-np.roll(x,4*j))**2) for j in n])
    np.testing.assert_allclose(sampled,exact,rtol=1.e-5,atol=2.e-8)
    assert np.max(rem) <= 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    controls()
    rows = []
    for p,q in CASES:
        limit = theory(p,q)
        assert limit > 0 and abs(measured(p,q,1536)-measured(p,q,1536,60)) < 1.e-8
        for i in [8,10,12,14,16,17]:
            N = 6*2**i
            value = measured(p,q,N)
            assert value > 0
            print(p,q,N,round(limit,8),round(value,8),round(value/limit,6),flush=True)
            rows.append([p,q,N,f"{limit:.10g}",f"{value:.10g}",f"{value/limit:.9g}"])
    with Path(__file__).with_name("averaged.csv").open("w",encoding="ascii",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow(["p","q","N","D_limit","D_averaged_trial","ratio"])
        writer.writerows(rows)
