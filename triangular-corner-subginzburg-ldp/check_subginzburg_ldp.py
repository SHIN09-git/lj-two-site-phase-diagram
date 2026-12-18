from fractions import Fraction as F
from random import Random
from math import log,sqrt

r=Random(23)
checks=0
for N in range(5,17):
    X=[[r.randrange(-25,26) for _ in range(3)] for _ in range(N)]
    for b in range(1,N):
        d=[[X[(i+b)%N][p]-X[i][p] for p in range(3)] for i in range(N)]
        cov=[[F(r.randrange(-9,10),13) for q in range(3)] for p in range(3)]
        coef=[[[F(r.randrange(-6,7),7) for k in range(3)]for q in range(3)]for p in range(3)]
        assert sum(coef[p][q][k]*dx[p]*cov[q][k] for dx in d
                   for p in range(3) for q in range(3) for k in range(3))==0
        checks+=1
for delta in [F(1,10),F(1,4),F(1,2),F(3,4)]:
    for A in [F(1,20),F(2),F(9,4)]:
        x=A/(1-delta)
        assert A*x-(1-delta)*x*x/2==A*A/(2*(1-delta))
for N in [16,64,256,4096,65536]:
    L=log(N+2); T=sqrt(L)
    eps=1/(N*N*L**3)
    eta=sqrt(T)/(N*N)
    lmin=T/(N*N)
    assert abs(eta*eta/lmin*N*N-1)<1e-14
    assert eps*N*N*L*L<1 and eps*N*N*sqrt(T)*L<1
    # new window but outside previous εN³→0 asymptotic form.
    assert abs(eps*N**3*L**3/N-1)<1e-14
print(checks,"exact translation-mean cancellations, 12 transport bounds and 5 threshold probes")
