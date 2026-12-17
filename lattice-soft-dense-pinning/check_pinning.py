import mpmath as m
import numpy as np
m.mp.dps=85
Omega=m.sqrt(3)/2
r2=16*m.pi**2/9
g2=16*m.pi**2/3
# Normalized dual theta actual at Gamma and K with K=(1/3,1/3).
for a in map(m.mpf,['.25','.19','.14']):
    ans=m.mpf(0)
    for A,t in [(3,2),(2,5)]:
        S0=SK=m.mpf(0)
        for i in range(-5,6):
            for j in range(-5,6):
                S0+=m.exp(-g2*(i*i+i*j+j*j)/(4*t*a*a))
                x=m.mpf(i)-m.mpf(1)/3;y=m.mpf(j)-m.mpf(1)/3
                SK+=m.exp(-g2*(x*x+x*y+y*y)/(4*t*a*a))
        ans+=2*m.pi*A*(S0-SK)
    first=6*m.pi*2*m.exp(-r2/(4*5*a*a))
    assert abs((10*m.pi-ans)/first-1)<m.mpf('1e-5')
# A signed mixture whose normal Fourier supremum is attained at finite |q|.
z=4*np.log(8)/3
q=2*np.sqrt(z)
pred=2*np.pi*(.5+.5*np.exp(-z/4)-np.exp(-z))
assert pred>np.pi
for a in [.23,.13]:
    n=int(np.ceil(14/a))
    t=np.arange(-n,n+1)
    i,j=np.meshgrid(t,t); X=a*(i+j/2); Q=X*X+.75*a*a*j*j
    w=1-np.cos(q*X)
    negative=-np.sum((-2*np.exp(-Q)+4*np.exp(-4*Q))*w)*float(Omega)*a*a
    assert abs(negative-pred)<1e-9
print('Three exponential corner corrections and two direct finite-q pinning thresholds pass')
