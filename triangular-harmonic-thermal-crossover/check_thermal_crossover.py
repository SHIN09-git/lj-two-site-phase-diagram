import mpmath as m
m.mp.dps=52
def bose(x):
    return m.log(-m.expm1(-x)) if x<20 else m.log1p(-m.exp(-x))
def ph(q,th):
    s=m.sqrt(1+th)
    return m.quad(lambda x:x*bose(m.sqrt(th*(x/s)**2+(x/s)**q))/(s*s),[0,1,4,10,30,m.inf])
for q in map(m.mpf,['2.5','3','3.6','4']):
    gam=4/q
    a=-(2/q)*m.gamma(gam)*m.zeta(1+gam)
    assert abs(ph(q,0)/a-1)<m.mpf('1e-42')
    th=m.mpf('1e8')
    assert abs(th*ph(q,th)/(-m.zeta(3))-1)<m.mpf('1e-7')
    heat=(2/q)*m.quad(lambda e:e**(gam+1)*m.exp(-e)/m.expm1(-e)**2,[0,1,8,25,m.inf])
    assert abs(heat/(-gam*(1+gam)*a)-1)<m.mpf('1e-42')
# Marginal logarithm: dimensional shell from a direct unscaled kernel
# approaches the q=4 profile in rescaled variables, not a naive T^2 coefficient.
L=m.mpf(110)
rT=m.exp(-L)
eps=rT*rT*m.sqrt(L)
for th in map(m.mpf,['0','0.6','5']):
    # Inner analytic local toy E=r²*sqrt(log(1/r)); beyond y=50 its
    # increasing exponent on the physical interval makes mass negligible.
    def integrand(y):
        if y==0:return m.mpf(0)
        r=rT*y
        w=m.sqrt(th*y*y+r**4*(-m.log(r))/eps**2)
        return y*bose(w)
    raw=m.quad(integrand,[0,1,4,10,30,50])
    assert abs(raw/ph(m.mpf(4),th)-1)<m.mpf('.02')
print('Four Bose laws, large-detuning limits, four heat constants and three q=4 rescaling checks pass')
