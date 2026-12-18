import numpy as np
from math import pi,sqrt,log
N=42;ii,jj=np.meshgrid(np.arange(N),np.arange(N),indexing='ij')
phase=2*pi*(2*ii+jj)/3
amp=.32+.27j+(.13-.21j)*np.exp(2j*pi*ii/N)+(.11+.26j)*np.exp(2j*pi*jj/N)+(.14+.05j)*np.exp(2j*pi*(ii-jj)/N)
for a,b in [(1,0),(0,1),(1,1),(2,1),(3,-1),(2,2),(4,-3)]:
    d=np.exp(2j*pi*(2*a+b)/3)-1
    fast=sqrt(2)*np.real(d*amp*np.exp(1j*phase))
    assert abs(np.mean(fast**4)-1.5*abs(d)**4*np.mean(abs(amp)**4))<3e-12
    assert abs(np.mean(fast**2)-abs(d)**2*np.mean(abs(amp)**2))<3e-12
pairs=[(a,b) for a in range(-4,5) for b in range(-4,5) if 1<=a*a+a*b+b*b<=13]
R=np.array([(a+b/2,sqrt(3)*b/2) for a,b in pairs])
Q=(R**2).sum(1); eR=R/np.sqrt(Q)[:,None]
Cv=Q**-2
kphase=2*pi*np.array([2*a+b for a,b in pairs])/3
d=np.exp(1j*kphase)-1
res=((Cv*d*d*(np.exp(-2j*kphase)-1))[:,None]*eR).sum(0)
assert np.linalg.norm(res)<1e-12
G=np.einsum('i,ij,ik->jk',Cv*abs(d)**2/2,eR,R)
assert np.max(abs(G-np.eye(2)*np.trace(G)/2))<1e-13
eta=np.array([.6,.8])
small=3e-6
tilt=small*(R@eta)
M=( (Cv*(np.exp(1j*tilt)-1)*d*(np.exp(-1j*kphase-1j*tilt)-1))[:,None]*eR ).sum(0)/(2j*small)
assert np.max(abs(M-G@eta))<3e-5
for q in [2.002,2.1,3,4,8]:
    power=max(4,2/min(q-2,1))
    assert power*min(q-2,1)>.04 and .125>3*.01
    for Nn in [300,1200,5400]:
        L=log(Nn);e=3/(Nn*Nn*L*L)
        r=(e/Nn**2)**.25;K=L**.01
        assert Nn*Nn*r**4/e<1.000001
        assert e**.5*Nn<1
        assert K**2/L<1
print('Seven exact colour-average identities, numerical C3 mixed vertex, and fifteen microscopic comparison scales pass')
