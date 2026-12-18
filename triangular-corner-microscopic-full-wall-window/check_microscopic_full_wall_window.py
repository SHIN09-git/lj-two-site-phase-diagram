import numpy as np
from fractions import Fraction as F
N=30
k=2*np.pi*np.array([2,1])/N
d=np.array([[0,0],[1,0],[0,1]])
K=2*np.pi*np.array([1,-1])/3
S=np.exp(-1j*np.outer(np.arange(3),d@K))/np.sqrt(3)
assert np.max(abs(S@S.conj().T-np.eye(3)))<1e-15
for nu in (0,1,2):
    q=np.exp(1j*(d@(k+nu*K)))
    exact=S@(np.exp(-1j*d@k)*q)
    want=np.sqrt(3)*np.eye(3)[nu]
    assert np.max(abs(exact-want))<2e-15
rng=np.random.default_rng(312)
for j in range(100):
    q=rng.normal(size=3)+1j*rng.normal(size=3)
    x=rng.normal(size=3)/70
    y=S@(np.exp(-1j*x)*q)
    z=S@q
    l=S@(-1j*x*q)
    exact=np.sum(abs(y[1:])**2)-np.sum(abs(z[1:])**2)
    first=-2*np.real(np.conj(z[0])*l[0])
    assert abs(exact-first)<3*(np.max(abs(x))**2)*np.linalg.norm(q)**2+1e-12
M=7
grid=np.arange(N)/N
for shift in (.002,.087,.112):
    Kpos=abs(sum(np.exp(2j*np.pi*m*(grid-shift)) for m in range(M)))**2/M
    assert min(Kpos)>=0 and abs(np.mean(Kpos)-1)<2e-15
assert F(2)-1==1 and F(1,2)+F(1,2)==1
print("three exact folded-pocket modes, 100 direct phase remainder probes and three positive partition-of-unity checks")
