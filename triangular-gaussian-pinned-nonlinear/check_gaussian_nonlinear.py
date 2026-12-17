import math
import numpy as np
import sympy as S
r,t,z=S.symbols('r t z')
ee=S.exp(-t*(r*r+z*z))
assert S.diff(ee,z,2).subs(z,0)/2==-t*S.exp(-t*r*r)
assert S.diff(ee,z,4).subs(z,0)/24==t*t*S.exp(-t*r*r)/2
v=np.arange(-160,161); m,n=np.meshgrid(v,v)
Q=m*m-m*n+n*n; mask=Q%3!=0
G=16*math.pi**2/3*(m*m+m*n+n*n)
C=2*math.pi/math.sqrt(3)
for s in [.035,.09,.2,.5,1,1.5,2,3,8]:
    ex=np.exp(-s*Q); s1=np.sum(Q*ex);s2=np.sum(Q*Q*ex)
    z=G/(4*s); eg=np.exp(-z)
    s1d=C/s**2*np.sum((1-z)*eg);s2d=C/s**3*np.sum((z*z-4*z+2)*eg)
    assert abs(s1/s1d-1)<1.e-12 and abs(s2/s2d-1)<1.e-12
    assert (np.sum(z*(z-2)*eg)>0 if s<=2 else s*s2>2*s1)
def coeff(a,A,t):
    s=t*a*a; ex=np.exp(-s*Q)
    L=3*s/8*np.sum(Q*Q*ex)-np.sum(Q*ex)/4
    return np.array([A*t*t*a/3*np.sum(Q[mask]*ex[mask]),A*t*t/12*np.sum(ex[mask]),A*2*t*L])
for a in [.8,1.2,2]:
    D,B,L=sum((coeff(a,A,t) for A,t in [(1.5,.2),(.7,1.9),(6,.08)]))
    assert 0<D*D/(4*B*L)<2/3
print('Nine direct/dual shell identities, scalar Gaussian derivatives and three mixture bounds pass')
