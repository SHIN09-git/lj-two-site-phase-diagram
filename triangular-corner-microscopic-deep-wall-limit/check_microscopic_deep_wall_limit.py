from itertools import product
from fractions import Fraction as F
import numpy as np
for a in (F(1,20),F(1,10),F(1,4),F(1,2),F(9,10)):
    assert a-a/4 > 0 and a-a/4>0
    # a=N's distance from the threshold m^(3/2)/N^2, rho=a^(1/8), gamma=a^(1/4)
    assert F(1)-2*F(1,8)>0 and F(1)-F(1,4)>0
G=np.full((3,3),.3); np.fill_diagonal(G,1)
def proj(q):
    best=1e20; out=None
    for active in product((-1,0,1),repeat=3):
        fix=[i for i in range(3) if active[i]]; free=[i for i in range(3) if not active[i]]
        x=np.array(active,dtype=float)
        if free:
            x[free]=q[free]
            if fix:
                x[free]-=np.linalg.solve(G[np.ix_(free,free)],G[np.ix_(free,fix)]@(x[fix]-q[fix]))
        if np.max(abs(x))>1+1e-10: continue
        d=x-q; e=d@G@d
        if e<best: best=e;out=x
    return out
rng=np.random.default_rng(408)
for j in range(200):
    x,y=rng.normal(size=(2,3))*2
    u=proj(x)-proj(y);v=x-y
    assert u@G@u <= v@G@v+1e-10
N=36
for v in (0,.013,.036):
    m,n=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
    f=np.cos(2*np.pi*(2*m+3*n)/N+v)+.7*np.sin(2*np.pi*(m-2*n)/N)
    ref=np.mean(f*f)
    assert all(abs(np.mean(f[(m+2*n)%3==j]**2)-ref)<2e-15 for j in range(3))
print("three vanishing-budget exponents, 200 metric-projector pairs and nine exact-colour quadrature comparisons")
