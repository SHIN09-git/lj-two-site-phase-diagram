from math import pi, sqrt
import numpy as np
O=sqrt(3)/2
def field(N,e):
    x=np.arange(N)*O/N
    half=(np.arange(N) >= N//2)
    y=(np.arange(N) % (N//2))*O/N
    dd=np.minimum(y,O/2-y)
    t=np.where(half,-1.,1.)*np.sin(np.minimum(dd/e,pi/2))
    assert np.max(np.abs(t[:N//2]+t[N//2:]))<1e-11
    z=np.where((np.arange(N)[:,None]+2*np.arange(N)[None,:])%3==0,t[None,:],
      np.where((np.arange(N)[:,None]+2*np.arange(N)[None,:])%3==1,1.,-1.))
    assert abs(np.mean(z))<1e-13 and np.max(np.abs(z))<=1
    F=np.fft.fft(z,axis=0)/N
    inds=set((0,N//3,2*N//3))
    assert max(float(np.max(np.abs(F[i]))) for i in range(N) if i not in inds)<4e-16
    f=np.fft.fft(t)/N
    k=2*pi*np.fft.fftfreq(N,d=O/N)
    measured=np.sum(k*k*abs(f)**2)
    target=pi/(O*e)
    return abs(measured/target-1)
for N in (96,192,384):
    for eps in (.04,.03,.02):
        error=field(N,eps)
        assert error<2/(N*eps)
for j in range(1,61):
    assert sum(1/(j+k*120)**4 for k in range(1,13))<2/120**4
print("nine exact sample-colour/mean, separated-pocket and wall-derivative replays; 60 finite alias moment brackets")
