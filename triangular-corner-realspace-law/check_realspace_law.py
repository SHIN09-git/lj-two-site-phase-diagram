import numpy as np
from math import log
for N in [384,768,1152]:
    k=2*np.pi*np.arange(N)/N
    kap=(2/3)*(6-2*np.cos(k[:,None])-2*np.cos(k[None,:])-2*np.cos(k[:,None]-k[None,:]))
    a=np.zeros_like(kap)
    mask=kap>1e-24
    a[mask]=1/kap[mask]
    G=np.fft.ifft2(a).real
    js=[int(N**gam) for gam in [.25,.5,.75]]
    central=np.sqrt(3)/(4*np.pi)
    for j,k2 in zip(js[:-1],js[1:]):
        expect=central*np.log(k2/j)
        assert abs((G[j,0]-G[k2,0])-expect)<.027
    assert abs(G[0,0]/np.log(N)-central)<.025
    # Scaling of reciprocal convolution controlling the horizontal shift.
    p=np.arange(N);p=np.minimum(p,N-p)
    d=p[:,None]**2+p[None,:]**2
    b=np.zeros_like(a);b[d>0]=1/d[d>0]
    conv=np.fft.ifft2(np.fft.fft2(b)**2).real
    assert 0<(b*conv).sum()<300
S=np.array([[1,.8,.3,0],[.8,1,.3,0],[.3,.3,1,0],[0,0,0,1.]])
assert np.linalg.eigvalsh(S).min()>0
print('Nine mesoscopic overlap probes, three reciprocal convolution sums and a nested covariance check pass')
