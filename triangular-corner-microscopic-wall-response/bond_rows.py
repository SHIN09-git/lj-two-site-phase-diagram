"""Fold triangular Mie bond sums into row and color classes, retaining the power tail."""
from math import pi, sqrt
import numpy as np
from scipy.special import gamma, kv, zeta

AREA = sqrt(3)/2


def Z(s):
    return 6*zeta(s,1)*(zeta(s,1/3)-zeta(s,2/3))/3.**s


def E(t):
    return (1.-3.**(-1-t/2))*Z(1+t/2)


def positive_rows(t,power,ncell,terms=36):
    """Sum y**power * r**(-t-2) over n>0 grouped by n mod N, color 0,1,2."""
    assert ncell > terms >= 4
    exponent = t+1-power
    assert exponent > 1
    z = 1+t/2
    r = np.arange(1,ncell+1,dtype=float)
    scale = sqrt(pi)*gamma(z-.5)/(3*gamma(z)*AREA**exponent)
    part = scale*ncell**(-exponent)*zeta(exponent, r/ncell)
    a = AREA*r[:terms,None]/3
    j = np.arange(1,terms+1,dtype=float)
    b = 4*sqrt(pi)/(3.**(2*z)*gamma(z))*(pi*j/a)**(z-.5)*kv(z-.5,2*pi*a*j)
    b *= (3*a)**power * (1-2*((r[:terms,None]*j) % 2))
    result = np.tile(np.roll(part,1),(3,1))
    result[0,1:terms+1] += b.sum(axis=1)
    result[1,1:terms+1] += b@np.where(j%3==0,1.,-.5)
    result[2] = result[1]
    return result


def weights(t,power,ncell,terms=36):
    w = positive_rows(t,power,ncell,terms)
    w += (-1)**power*np.roll(w[:,::-1],1,axis=1)
    if power==0:
        # y=0, nontrivial shift. Same-color, same-row bonds have zero difference.
        w[1:,0] += (1-3.**(-t-2))*zeta(t+2,1)
    # (n mod N,kappa)=(0,0) never contributes. Set to zero for all channels.
    w[0,0] = 0
    return w


def channels(p,q,tau,ncell,terms=36):
    def base(t):
        return weights(t,0,ncell,terms)
    def higher(k):
        return ((p+2)*weights(p+2,k,ncell,terms)
                -(q+2)*tau*weights(q+2,k,ncell,terms))
    vert = tau*base(q)-base(p)
    horizontal = vert+higher(2)
    return vert,horizontal,higher(1),higher(0)


def corr(a,b):
    """Return mean(a(x)*b(x+v)), all three shifts and all row offsets."""
    assert a.shape==b.shape and a.ndim==2
    axes = (0,1)
    x = np.fft.rfftn(a,axes=axes)
    y = np.fft.rfftn(b,axes=axes)
    return np.fft.irfftn(np.conj(x)*y,s=a.shape,axes=axes)/a.size


def pair(a,b):
    tab = corr(a,b)
    return 2*tab[0,0]-tab-np.roll(tab[::-1,::-1],(1,1),axis=(0,1))


def cube(u,f):
    raw = corr(f*f,u)-2*corr(f,u*f)
    return raw-np.roll(raw[::-1,::-1],(1,1),axis=(0,1))


def quartic(f):
    a = corr(f,f**3)
    return 2*a[0,0]-4*(a+np.roll(a[::-1,::-1],(1,1),axis=(0,1)))+6*corr(f*f,f*f)


def harmonic_delta(vert,d,m,f,b):
    """M * (Q(f+b/M^2)-Q(f)), separating the exact optical mass."""
    mid = f+b/(2*m*m)
    n = f.shape[1]
    optical = ((mid-mid.mean(axis=0))*b).mean()
    c = corr(mid,b)
    rel = c[:,0:1]-c
    return -2*m*optical + d*n*n/m*np.sum(vert*rel)
