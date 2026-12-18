import numpy as np
from math import pi,sqrt
p,q=8.,4.
pairs=np.array([(i,j) for i in range(-6,7) for j in range(-6,7) if 0<i*i+i*j+j*j<=19])
R=np.column_stack((pairs[:,0]+pairs[:,1]/2,sqrt(3)*pairs[:,1]/2))
Q=np.sum(R*R,axis=1)
phase=2*pi*(2*pairs[:,0]+pairs[:,1])/3
csl=(2*pairs[:,0]+pairs[:,1])%3!=0
E=lambda z:np.sum(Q[csl]**(-z))
r,s=(p+2)/2,(q+2)/2
tau=E(r)/E(s)
g=3*p*(p-q)*E(r)/8
beta=27*p*((p+2)*E(r+1)-(q+2)*tau*E(s+1))/32
b=np.array([2*pi,-2*pi/sqrt(3)])
en=b/np.linalg.norm(b)
cc=R@en/np.sqrt(Q)
alp=.5*np.sum((R@en)**2*p*(((p+2)*cc**2-1)*Q**(-r)-tau*((q+2)*cc**2-1)*Q**(-s)))
C=.5*np.sum((R@en)**2*np.cos(phase)*p*(tau*Q**(-s)-Q**(-r)))

T=np.linspace(0,2*pi,4096,endpoint=False)
W=.2+.16*np.cos(T)
gradW=-.16*np.linalg.norm(b)*np.sin(T)
gradU=.17*np.linalg.norm(b)*np.cos(T)
exact=np.mean(alp*gradU**2/2+C*gradW**2/2+g*W**2*gradU+beta*W**4)
last=100
for N in [36,72,144,288]:
    x,y=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
    phi=2*pi*x/N
    u=.17*np.sin(phi)/N
    z=sqrt(2)*(.2+.16*np.cos(phi))*np.cos(2*pi*(2*x+y)/3)/N
    tot=0.
    for a,v,qq in zip(pairs,R,Q):
        sh=(-a[0],-a[1])
        du=np.roll(u,sh,axis=(0,1))-u
        dz=np.roll(z,sh,axis=(0,1))-z
        ab=np.log1p((2*(v@en)*du+du*du+dz*dz)/qq)
        tot+=np.sum(qq**(-p/2)*np.expm1(-p*ab/2)-(p/q)*tau*qq**(-q/2)*np.expm1(-q*ab/2))/2
    err=abs(N*N*tot-exact)
    print(N,N*N*tot,exact,err)
    assert err<last
    last=err
assert last<.003
print('Four direct microscopic-energy levels reproduce the independently computed continuum functional')
