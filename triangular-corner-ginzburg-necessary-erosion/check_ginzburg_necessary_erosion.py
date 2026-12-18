from fractions import Fraction as F
from math import log,sqrt
import numpy as np

# General finite version of projection-compatible covariance domination.
rng=np.random.default_rng(52)
for n in [4,8,13,27]:
    Q=np.linalg.qr(rng.normal(size=(n,n)))[0]
    A=Q@np.diag(np.linspace(.3,3,n))@Q.T
    Z=rng.normal(size=(n,n))
    B=A+Z.T@Z
    for k in [1,n//2,n-1]:
        U=Q[:,:k]
        gap=np.linalg.inv(U.T@A@U)-U.T@np.linalg.inv(B)@U
        assert np.linalg.eigvalsh(gap)[0]>-1e-12

assert (3*F(1,4))**2/2==F(9,32)<1
for N in [64,1024,4096,65536,2**20]:
    b=int(sqrt(N));L=log(N);T=sqrt(L)
    assert N*N/(T*b*b)>1    # low projection exceptions super-speed
    assert ((N/b)**2*N**(-9/32)/sqrt(L))/L**2 > .035
    e=1/(N*N*L*L)
    assert e*b*b*T*T<1     # low projected reference typical small
for d in [F(1,8),F(1,5),F(1,4)]:
  for l in [F(1,5),F(1),F(2)]:
    for x in [F(0),F(1,4),F(2),F(8)]:
        # W2^2 <=2D, substitute x=sqrt(2D).
        assert l*x+d*x*x/2-x*x/2<=2*l*l-x*x/4
print("12 finite covariance dominations, 5 block/low-projection scales and 36 restricted entropy checks")
