"""Evaluate exact wall formulas in physical Hessian units, not laboratory units."""
from flint import arb as R
from axes import stiffness, zeta


def coefficients(p, q):
    p, q = R(p), R(q)
    tau, z, c, lon, tr = stiffness(p, q)
    spacing = tau**(1/(p-q))
    common = p*spacing**(-p-2)
    r, s = 1+p/2, 1+q/2

    def e(x):
        return (1-R(3)**(-x))*zeta(x)

    beta = 27*common/(32*spacing**2)*((p+2)*e(r+1)-(q+2)*tau*e(s+1))
    g = 3*common*(p-q)*tau*e(s)/(8*spacing)
    return common*(z+2*c)/18, common*lon, g, beta, common*c


def calculate(p, q, B=1, kappa=1):
    B, kappa = R(B), R(kappa)
    h, alpha, g, beta, optical = coefficients(p, q)
    r2 = 8*B**2/9
    om = (2/(9*h)).sqrt()
    a, v = R.pi()/(2*om), 2*B**2/9
    ki, ko = 2*kappa/3, 8*kappa/9
    li, lo = (2*ki/alpha).sqrt(), (2*ko/alpha).sqrt()
    part = g*v*om/(4*alpha*om**2+2*ki)
    tail = 2*om*part/(li/(li*a).tanh()+lo)
    gain = g*v*om*(part*a/2+tail*2*om/(4*om**2+li**2))
    locked = g*v*om*part*a/2
    free = g**2/(2*alpha)*v**2*3*a/4
    sigma = R.pi()*B**2*(2*h).sqrt()/3
    bare = beta*sigma/2*(B**2/6-2*r2)
    assert 0 < locked < gain < free
    full = 4*(bare-gain)/R(3).sqrt()
    return {key: value for key, value in locals().items() if isinstance(value, R)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    from wall_examples import CASES
    for params, row in CASES.items():
        s = calculate(*params)
        for key, value in row.items():
            assert abs(s[key]-R(value)) < abs(s[key])*R('1e-14')
        if params[0] == 12:
            assert R('6.53724990') < s['gain'] < R('6.53724991')
            assert R('-361.198078') < s['full'] < R('-361.198077')
        print(params)
        for name in ["h","alpha","g","beta","om","a","sigma","tail",
                     "locked","gain","free","bare","full"]:
            print(name, s[name].str(16))
