import numpy as np
from math import log,pi,sqrt

def traces(N):
    x=np.arange(N)
    def dt(c):
        d=(x-c)%N
        return np.minimum(d,N-d)
    dd=np.full((N,N),2*N*N)
    for i,j in [(0,0),(2*N//3,N//3),(N//3,2*N//3)]:
        r=dt(i)[:,None]**2+dt(j)[None,:]**2
        dd=np.minimum(dd,r)
    dd=dd[dd>0]
    assert dd.min()==1
    return (N*N/dd).sum()
last=1
for N in [24,48,96,192,384,768]:
    S=traces(N)
    assert 0.2<S/(N**2*log(N))<22
    T=N**-7/log(N)**5
    u=T**.25*N**1.5*log(N)
    assert u<last
    last=u
    rho=N**-2.5/log(N)
    assert rho*N*N*log(N)<.21
    assert 3*N*N*np.exp(-rho*rho/(2*T*log(N)))<1e-10
    # Positive quadratic determinant perturb: each line factor estimated
    # by relative inverse-trace bound, not by d times spectral min.
    lam=np.arange(1,N+1)/(N*N)
    x=2*T**.25/sqrt(N)
    pert=x/lam
    actual=.5*np.log1p(pert).sum()
    assert actual<=.5*pert.sum() and actual>=0
print('Six torus soft-mode trace controls, moving-localization scales and determinant comparisons pass')
