from math import log,sqrt
for N in [30,300,3000,300000]:
    n=N*N;eps=N**-4/log(N)**.5
    calc=1/(eps*n)
    assert abs(n/calc-1/sqrt(log(N)))<1e-14
    assert eps*n*n<1
    assert eps*N**3*log(N)<.2
    assert N*sqrt(eps)*log(N)<.2
    assert (6*log(N))/calc<.1
# Illustrate why crude d log N volume entropy need not be negligible,
# even though taking a fixed fraction of the same Gaussian volume is.
for N in [24,240,2400]:
    n=N*N;eps=N**-4/sqrt(log(N))
    speed=1/(eps*n)
    assert n/speed<1<n*log(N)/speed
print('Four hard-energy and two-scale Gaussian volume regimes pass; crude full cube volume would fail on the examples')
