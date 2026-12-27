"""Independent checks for the folding, translations and cubic cancellation."""
from fractions import Fraction as F
from itertools import product
import numpy as np

N = 36
RNG = np.random.default_rng(18931)
I, J = np.indices((N,N))
COLOR = (I-J) % 3
K = np.array([N//3, -N//3])
D = [(1,1),(2,-1),(-1,2)]
TAU = 2j*np.pi


def wave(l, m, x, y):
    return np.exp(TAU*(l*x+m*y))


def placement():
    """Sample a positive Fourier kernel at non-grid points in primitive coordinates."""
    f = RNG.uniform(-1,1,(N,N))
    f -= f.mean()
    f /= np.max(abs(f))
    basis = [(x,y) for x,y in product(range(-2,3),repeat=2) if x*x-x*y+y*y <= 4]
    # The kernel is a squared modulus. Frequency support lies below the color cut.
    Fk = np.fft.fft2(f)/N**2
    err = 0.
    for x,y in RNG.random((30,2)):
        kernel = abs(sum(wave(l,m,x-I/N,y-J/N) for l,m in basis))**2/len(basis)
        for c in range(3):
            assert abs(3*np.mean(kernel*(COLOR == c))-1) < 1.e-12
            expected = 3*np.mean(kernel*f*(COLOR == c))
            folded = 0j
            for i,j in basis:
                for u,v in basis:
                    k = np.array([i-u,j-v])
                    amp = sum(Fk[tuple((k+s*K) % N)]*np.exp(TAU*s*c/3)
                              for s in [-1,0,1])
                    folded += amp*wave(*k,x,y)/len(basis)
            err = max(err,abs(folded-expected))
            assert abs(folded) <= 1+1.e-12
    assert err < 1.e-12
    print("30 off-grid points x 3 colors, max error",err)


def midpoint():
    # Integer toy translation-invariant quadratic. Not a model of long-range Mie.
    f = RNG.integers(-6,7,(N,N),dtype=np.int64)

    def q(x):
        return sum(c*int(np.sum((np.roll(x, (i,j),(0,1))-x)**2))
                   for i,j,c in [(1,0,-4),(2,-1,7),(3,8,1)])
    for v in D:
        g = np.roll(f, v,(0,1))
        assert np.array_equal(COLOR, np.roll(COLOR,v,(0,1)))
        assert q(f-g) == 4*q(f)-q(f+g)
    for i,j in product(range(-6,7),repeat=2):
        if i == j == 0:
            continue
        # (2/9) sum over the three unoriented shortest directions.
        assert F(2,9)*sum((i*x+j*y)**2 for x,y in D) == F(4,3)*(i*i-i*j+j*j)
    print("Integer midpoint and isotropic quadratic translation symbol OK")


def cubic():
    # The threefold rotation in 60-degree primitive coordinates.
    rot = lambda i,j: (-i-j,i)
    for i,j in product(range(-12,13), repeat=2):
        a = rot(i,j)
        b = rot(*a)
        assert (a[0]-a[1]) % 3 == (i-j) % 3 == (b[0]-b[1]) % 3
        assert (i+a[0]+b[0],j+a[1]+b[1]) == (0,0)
    # Differentiate u clip(v,-|u|,|u|) on its two smooth regions.
    for u,v,du,dv in product(range(-5,6),repeat=4):
        if abs(u) >= abs(v):
            dp = u*dv+v*du
        else:
            dp = (1 if v > 0 else -1)*2*abs(u)*du
        assert abs(u*dv-dp) <= 3*min(abs(u),abs(v))*(abs(du)+abs(dv))
    print("625 color orbits and 14641 branch derivative checks")


def average():
    # Include harmonics above N and negative frequencies aliasing into zero.
    freqs = np.array([-2*N,-1-N,-1,0,1,N+1,2*N])
    amps = np.array([1+2j,3-2j,-2+1j,1,-2-1j,3+2j,1-2j])/12
    y = np.arange(N)/N
    weights = (np.arange(N)+1.)/N
    results = []
    for r in range(9):
        signal = sum(a*np.exp(TAU*f*(y+r/(9*N))) for a,f in zip(amps,freqs))
        results.append(weights@(abs(np.fft.fft(signal)/N)**2))
    independent = weights[freqs % N]@(abs(amps)**2)
    assert abs(np.mean(results)-independent) < 1.e-12
    assert max(results)-min(results) > 1.e-3
    print("Translations remove alias cross terms, spread before averaging",np.ptp(results))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    placement()
    midpoint()
    cubic()
    average()
