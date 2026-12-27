"""Numerical controls for the eroded cap. Deliberately use the original contact problem."""
import mpmath as mp

mp.mp.dps = 60
R = mp.mpf
a, b = R(2), R(1)
ac = a*a/b
bc = ac-b
c, d = 2*bc/(3*ac), b*bc
omega, g = R(1), R(1)
L0 = abs(g)*2*bc**2*omega/9
critical = d*L0**2/(8*a*a*c*c)


def height(A, rho):
    # H = minimum available height over all contact directions.
    # The derivative of sqrt(A^2-(rho+a v)^2)-b sqrt(1-v^2)
    # changes sign once for rho>0. Squaring and rearranging gives
    # b^2 A^2 = (rho/v + a)^2 (a^2 - (a^2-b^2) v^2), strictly decreasing RHS.
    left, right = R(0), R(1)
    for _ in range(186):
        u = (left+right)/2
        if (rho+a*u)**2*(a*a-(a*a-b*b)*u*u) > (b*A*u)**2:
            left = u
        else:
            right = u
    u = (left+right)/2
    return mp.sqrt(A*A-(rho+a*u)**2)-b*mp.sqrt(1-u*u)


def envelope(ell, r):
    slope = lambda u: 2*a*r+2*ell*u-d*u**3
    u = mp.sqrt(2*max(0,ell)/d)
    v = max(1, u+1)
    while slope(v) > 0:
        v *= 2
    for _ in range(190):
        mid = (u+v)/2
        if slope(mid) > 0:
            u = mid
        else:
            v = mid
    return c*(2*a*r*u+ell*u*u-d*u**4/4-max(0,ell)**2/d)


def gain(ell, L):
    t = d*L**2/(8*a*a*c*c)
    return c/d*(max(0,t-ell)**2-min(0,ell)**2)


def check_height():
    for ell in [R("-1.5"), R(0), R(".75"), critical, R(2)]:
        errors = []
        for eps in [R(".01"), R(".001"), R(".0001")]:
            A = ac-ell*eps*eps/b
            B = height(A, R(0))
            error = 0
            for r in map(R, ["0.03", ".4", "1", "1.7"]):
                H = height(A, eps**3*r)
                trial = 2*(B**2-H**2)/(3*eps**4)
                error = max(error, abs(trial-envelope(ell,r)))
            errors.append(error)
        print("ell", ell, "max contact errors", *(mp.nstr(x, 6) for x in errors))
        assert errors[2] < errors[1]/80 < errors[0]/6400 and errors[2] < R("1e-6")
        for L in [R(0), L0/3, L0/2, L0]:
            u = L/(2*a*c)
            r = max(R(0), (d*u**3-2*ell*u)/(2*a))
            exact = gain(ell, L)
            assert abs(exact-(L*r-envelope(ell,r))) < R("1e-48")
            for t in [R(0), r/2, 2*r, r+1]:
                assert L*t-envelope(ell,t) <= exact+R("1e-48")


def integral(ell):
    lo = mp.asin(mp.sqrt(max(ell,0)/critical))/(2*omega)
    return 4*mp.quad(lambda x: gain(ell, L0*mp.sin(2*omega*x)), [lo, mp.pi/(4*omega)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_height()
    assert critical == R("1.5")
    assert abs(integral(0)-9*mp.pi/64) < R("1e-45")
    assert integral(critical) == 0
    constant = 16*c/(15*omega*d*mp.sqrt(critical))
    for delta in map(R, ["1e-2", "1e-4", "1e-6", "1e-8"]):
        ratio = integral(critical-delta)/(delta**R("2.5")*constant)
        print("offset", delta, "ratio to 5/2 law", mp.nstr(ratio, 14))
        assert abs(ratio-1) < delta
