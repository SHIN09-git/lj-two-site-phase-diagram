from fractions import Fraction as F
import mpmath as m
m.mp.dps=58
for x in range(-12,13):
    for y in range(-12,13):
        z=-x-y
        dif=[x-y,y-z,z-x]
        r2=sum(a*a for a in dif)
        assert r2==3*(x*x+y*y+z*z)
        assert 2*sum(a**4 for a in dif)==r2*r2
for j in range(39):
    t=2*m.pi*j/39
    h=[m.sqrt(m.mpf(2)/3)*m.cos(t+2*m.pi*k/3) for k in [-1,0,1]]
    assert abs(sum((h[k]-h[k-1])**6 for k in range(3))-m.mpf('.75')*(10-m.cos(6*t)))<m.mpf('1e-54')
for eta in map(m.mpf,['-4','-1','0','.5','2','9']):
    Z=m.quad(lambda u:m.exp(-u*u-eta*u),[0,1,5,m.inf])
    erfcZ=m.sqrt(m.pi)/2*m.exp(eta*eta/4)*m.erfc(eta/2)
    assert abs(Z/erfcZ-1)<m.mpf('1e-52')
    mu3=m.quad(lambda u:u**3*m.exp(-u*u-eta*u),[0,1,5,m.inf])/Z
    tiny=m.mpf('1e-6')
    # Preserve full integrability in the toy at large u with a uniform
    # finite radial cutoff, mirroring the local Gibbs ball. I1/I0 gives
    # exact angular integral before expansion.
    bounds=[0,1,3,8,12]
    o=m.quad(lambda u:m.exp(-u*u-eta*u+10*tiny*u**3)*m.besseli(0,tiny*u**3),bounds)
    a=-m.quad(lambda u:m.exp(-u*u-eta*u+10*tiny*u**3)*m.besseli(1,tiny*u**3),bounds)/o
    assert abs(a/(-tiny*mu3/2)-1)<m.mpf('.015')
    if not eta:assert abs(mu3-1/m.sqrt(m.pi))<m.mpf('1e-53')
assert F(1,48)*F(81,2)==F(27,32)
assert F(1,288)*F(81,4)==F(9,128)
print('625 exact quartic identities, 39 angular tests, six erfc and perturbative angular probes pass')
