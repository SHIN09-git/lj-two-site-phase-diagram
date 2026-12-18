from fractions import Fraction as F
import numpy as np
from math import log,pi,sqrt

def normal_moment(j):
    if j%2:return 0
    x=1
    for k in range(1,j,2):x*=k
    return x
def mean_sq(a,s):
    return a*a+2*s*s
def exact_four(a,s):
    from math import comb
    first=sum(comb(4,j)*a**(4-j)*s**j*normal_moment(j) for j in range(5))
    second=2*sum(comb(2,j)*a**(2-j)*s**j*normal_moment(j) for j in range(3))*s*s
    return first+second+3*s**4

for i in range(-10,11):
    a=F(i,9); s=F(2,7)
    for l in map(F,[0,'1/3','3/4',1]):
        X=(1-l)*exact_four(a,s)+l*mean_sq(a,s)**2
        assert X==a**4+4*(2-l)*s*s*a*a+4*(2-l)*s**4

cell=8*pi*pi/sqrt(3)
for N in [24,48,96,192,384,768]:
    k=2*pi*np.arange(N)/N
    r=(2/3)*(6-2*np.cos(k[:,None])-2*np.cos(k[None,:])-2*np.cos(k[:,None]-k[None,:]))
    z=1/r[r>1e-25]
    assert z.size==N*N-1
    S1=z.sum();S2=(z*z).sum()
    assert .6<S1/(N*N*log(N))/(2*pi/cell)<1.4
    assert .001<S2*log(N)**2/S1**2<.6
for N in [4,7,12]:
    a=F(3,11);l=F(N*N+2,N*N-1)
    local=a**4
    glob=local/(N*N)
    assert (1-l)*local+l*glob<0
print('84 rational Wick identities, six optical covariance ratios and three genuine quartic-unbounded checks pass')
