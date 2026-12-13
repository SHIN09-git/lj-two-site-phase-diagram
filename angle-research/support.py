"""16 exact outer supports for the Klein boundary of the LJ two-site problem.

Only Python standard library. Intervals are signed integers in units of 10^-127,
all operations rounded outwards. Input decimal seeds are NOT assumptions.
Uses the phase-region/curvature theorems and Fourier tail estimate of
SHIN09-git/lj-two-site-phase-diagram at ff571294e0dbae4728c6790fc084f174b867c7cb.
No import of that repository's code, polynomial table, or floating-point math.
"""
from fractions import Fraction as F
from functools import cache
from math import comb

S = 10**127
N = 136  # Fourier cutoff

def check(b, title="certificate failed"):
    if not b:
        raise ArithmeticError(title)

class I:
    """Closed interval [l/S, h/S]."""
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        check(isinstance(l, int) and isinstance(h, int) and l <= h, "interval")
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        y = iv(other)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.l * other, self.h * other
            return I(min(a, b), max(a, b))
        y = iv(other)
        t = (self.l*y.l, self.l*y.h, self.h*y.l, self.h*y.h)
        return I(min(t)//S, -((-max(t))//S))

    __rmul__ = __mul__

    def inv(self):
        check(self.l * self.h > 0, "division by interval containing zero")
        return I(S*S//self.h, -((-S*S)//self.l))

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I(self.l//other, -((-self.h)//other))
        return self * iv(other).inv()

    def __rtruediv__(self, other):
        return self.inv() * other

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0)
        if not n:
            return iv(1)
        a = self**(n//2)
        return a*a*self if n % 2 else a*a

    def lo(self): return F(self.l, S)
    def hi(self): return F(self.h, S)
    def mid(self): return F(self.l + self.h, 2*S)

def iv(a):
    if isinstance(a, I):
        return a
    check(isinstance(a, (int, F, str)), "non-rational input")
    q = F(a)*S
    return I(q.numerator//q.denominator, -((-q.numerator)//q.denominator))

def pad(a):
    b = iv(a).h
    check(b >= 0)
    return I(-b, b)

def atan_inv(d):
    # Alternating power series at 1/d.
    n = 96
    y = sum(iv((-1)**j)/((2*j+1)*d**(2*j+1)) for j in range(n))
    return y + pad(F(1, (2*n+1)*d**(2*n+1)))

PI = 16*atan_inv(5) - 4*atan_inv(239)

@cache
def zeta(s):
    # Euler-transform eta(s) = sum_{j>=0} Delta^j f(1)/2^(j+1)
    # with f(n)=n^-s. Coefficient at f(j+1) in the first r terms:
    # (-1)^j * 2^-r * sum_{i=j+1}^r comb(r,i). Each 0<=Delta^j f(1)<=1.
    check(isinstance(s, int) and s > 1)
    r = 440
    a, total = 2**r, iv(0)
    for j in range(r):
        a -= comb(r, j)
        total += iv((-1)**j * a)/(j+1)**s
    return (total+I(0,S))/2**r/(1-iv(1)/2**(s-1))

def exp_neg(x):
    check(0 < x.l and x.h < 7*S)
    y = p = iv(1)
    for n in range(1, 193):
        p = -p*x/n
        y += p
    return y + pad((p*x/193).hi())

def trig(x):
    check(0 < x.l and x.h < 2*S)
    c = a = iv(1)
    s = b = x
    u = x*x
    for j in range(1, 70):
        a = -a*u/(2*j*(2*j-1))
        b = -b*u/(2*j*(2*j+1))
        c += a
        s += b
    # First omitted term at j=70 is nonnegative.
    return c+pad((-a*u/(140*139)).hi()), s+pad((-b*u/(140*141)).hi())

def spectral(H, t):
    r = exp_neg(PI*H)
    c, s = trig(PI*t)
    c, s = c*r, s*r
    u, v = iv(1), iv(0)
    for n in range(1, N+1):
        u, v = c*u-s*v, s*u+c*v
        yield u, v

def slope(poly, s):
    # d/dy of y^-s exp(-z) Q(z), z proportional to y:
    # replace Q by z Q' - (s+z) Q and increase the exponent by 1.
    out = [F(0)]*(len(poly)+1)
    for k, c in enumerate(poly):
        out[k] += (k-s)*c
        out[k+1] -= c
    return out

@cache
def polynomials(p):
    q = [F(1)]
    for j in range(1, p):
        q = [-v/(2*j-1) for v in slope(q, 2*j-1)]
    out = [q]
    for j in range(3):
        out.append(slope(out[-1], 2*p-1+j))
    return tuple(tuple(map(iv,q)) for q in out)

@cache
def weights(n, s):
    d = [j for j in range(1, n+1) if n % j == 0]
    return (iv(sum(F(1, j**s) for j in d)),
            iv(sum(F(1, j**(s+2)) for j in d if j % 2)))

def evaluate(q, z):
    a = q[-1]
    for x in reversed(q[:-1]):
        a = a*z+x
    return a

def lattice(p, H, signal):
    # A=(sum,xx,xy,yy) along the moving center; AH,AT its H,t derivatives.
    s = 2*p - 1
    c = PI*comb(2*p-2, p-1)/4**(p-1)
    q = polynomials(p)
    y = 2/H
    f = [4*c*y**(s+i) for i in range(4)]
    mass = 2*c*y**s*zeta(s)
    yy = 2*c*s*(s+1)*y**(s+2)*(1-iv(1)/2**(s+2))*zeta(s+2)
    a = [2*zeta(2*p)+mass, iv(0), iv(0), yy]
    ah = [-s*mass/H, iv(0), iv(0), -(s+2)*yy/H]
    at = [iv(0)]*4
    for n, (co, si) in enumerate(signal, 1):
        full, odd = weights(n, s)
        w = PI*n
        r = w*2
        z = w*H
        v = [(-1)**n * g * evaluate(b,z) for g,b in zip(f,q)]
        a[0] += full*co*v[0]
        ah[0] += full*co*v[1]/2
        at[0] -= w*full*si*v[0]
        for i, (t, u) in enumerate(((-r*r*co, r*r*si), (-r*si, -r*co), (co, -si))):
            a[i+1] += odd*t*v[i]
            ah[i+1] += odd*t*v[i+1]/2
            at[i+1] += w*odd*u*v[i]
    n = N+1
    first = F(4*2*3**11*6*7**5*40**3*n**9, 14**n)
    tail = pad(first/(1-F((n+1)**9, 14*n**9)))
    return tuple(tuple(x+tail for x in row) for row in (a,ah,at))

def determinant(H,t):
    check(55* S <= H.l*64 and H.h*256 <= 547*S and 0<t.l and 2*t.h < S)
    moments = tuple(spectral(H,t))
    a, ah, at = lattice(3,H,moments)
    b, bh, bt = lattice(6,H,moments)
    x,y,z = [a[0]*b[i]-2*b[0]*a[i] for i in (1,2,3)]
    def deriv(da,db):
        u,v,w = [da[0]*b[i]+a[0]*db[i]-2*(db[0]*a[i]+b[0]*da[i]) for i in (1,2,3)]
        return u*z+w*x-2*y*v
    return x*z-y*y, deriv(ah,bh), deriv(at,bt)

SEEDS = """
1.275 0.17447906769382219547047573421631334193
1.40048238667422229153 0.19669894957524633603691628014418671272
1.40126449547367196525 0.19683957722134209707188816111097870011
1.58435094024569116391 0.22882183226890844456380888927273676143
1.5843713394472037 0.22882514729123426574616525569530853435
1.58517127434303902432 0.22895506929246216741214576586318578206
1.58517149168459627478 0.22895510457265865939930145462290126652
1.58517511101176490216 0.22895569208218226861306256763990986903
1.5851751110118160619743786969869656 0.22895569208219057314081436250357440486
1.5851751110118160619743786989869656 0.22895569208219057314081436282822483031
1.58519219322335955404 0.22895846492304251659785505633467958432
1.6265727467353406 0.23546173987706269814352209808166309441
1.70685960839505009031 0.24645167234892812175771430715443797859
2.04934055464867458177522386845360239460 0.20750366895194475098
2.04934055620008081929630348503945643045 0.20750366779362743262
2.08700524378837549571975345563824091906 0.1700
"""

def point(h, seed):
    H, t = iv(h), iv(seed)
    # A single Newton predictor; independent sign tests and an interval derivative.
    d, _, dt = determinant(H,t)
    t = iv((t-d/dt).mid()) + pad(F(1,10**65))
    check(determinant(H,iv(t.lo()))[0].l>0 and determinant(H,iv(t.hi()))[0].h<0,
          "current height does not bracket the center boundary")
    _, dh, dt = determinant(H,t)
    check(dt.h < 0)
    gp = -dh/dt
    sig = 1+H*H+t*t
    j = H+t*gp
    check(j.l > 0)
    V, K, m = 1-2/sig, 2*t/sig, t-sig*gp/(2*j)
    check(V.lo()>F(1,5) and V.hi()<1, "not in concave region")
    # A certified global majorant K(v) <= b0-m0*v on [0.20,V*].
    # m = -k'(V), b = K+m*V. Round intercept up and m down for v>=0.
    return (m.lo(), (K+m*V).hi()), (V,K,m,H,t)

@cache
def support_points():
    values = [point(*line.split()) for line in SEEDS.strip().splitlines()]
    check(len(values)==16 and all(x[0][0]<y[0][0] for x,y in zip(values,values[1:])))
    check(values[0][1][2].hi()<0, "the width maximum must be beyond 0.2")
    return values

if __name__ == "__main__":
    for (m,b), (V,K,_,H,t) in support_points():
        print("H",float(H.mid()),"t",float(t.mid()), "V",float(V.mid()),"m",float(m),"b",float(b))
