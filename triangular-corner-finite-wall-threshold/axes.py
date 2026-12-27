"""Arb enclosures of the two cap examples. Requires python-flint 0.9.0."""
from flint import arb as R, ctx

ctx.prec = 160


def zeta(u):
    return 6*u.zeta()*(u.zeta(R(1)/3)-u.zeta(R(2)/3))/R(3)**u


def stiffness(p, q):
    p, q = R(p), R(q)
    def e(x):
        return (1-R(3)**(-1-x/2))*zeta(1+x/2)
    tau = e(p)/e(q)
    pp, qq = zeta(p/2), tau*zeta(q/2)
    z = (qq-pp)/4
    c = ((R(3)**(1-q/2)-1)*qq-(R(3)**(1-p/2)-1)*pp)/8
    lon = ((3*p+2)*pp-(3*q+2)*qq)/16
    tr = ((p-2)*pp-(q-2)*qq)/16
    return tau, z, c, lon, tr


def check(p, q, a0, a1, s0, s1):
    tau, z, c, lon, tr = stiffness(p, q)
    assert tau > 0 and z > 0 and c > 0 and lon > 0 and tr > 0
    ratio2 = (1/lon+1/tr)/2/(1/z+2/c)
    assert R(a0) < ratio2.sqrt() < R(a1)
    assert R(s0) < ratio2 < R(s1)
    print(p, q, "tau_z, C_Z, C, alpha_L, alpha_T (common factor removed)")
    print(*(v.str(16) for v in (tau, z, c, lon, tr)))
    print("a/b", ratio2.sqrt().str(18), "(a/b)^2", ratio2.str(18))
    return ratio2


if __name__ == "__main__":
    # Independent normalization check at u=2 via the first 81x81 square.
    if not __debug__:
        raise RuntimeError("Run without -O.")
    partial = sum(1/R(i*i+i*j+j*j)**2 for i in range(-40,41)
                  for j in range(-40,41) if i or j)
    # max(|i|, |j|)=k contributes at most 8k/(3k^2/4)^2.
    assert 0 < zeta(R(2))-partial < R(64)/(9*40**2)
    lj = check(12, 6, ".07280997", ".07280998", ".00530129", ".00530130")
    mie = check(8, "2.5", "2.68648475", "2.68648476", "7.21720034", "7.21720035")
    assert lj < 1 and mie.sqrt() < 4 < mie < 9
