"""Direct Mie normal symbols; independent of the theta product method."""
from itertools import product
import numpy as np


def check(dim,R,p,q,N):
    m=np.array([z for z in product(range(-R,R+1),repeat=dim) if any(z)])
    d2=(m*m).sum(axis=1).astype(float)
    r,s=(p+2)/2.,(q+2)/2.
    odd=m.sum(axis=1)%2!=0
    t0=np.sum(d2**(1-r))/np.sum(d2**(1-s))
    tM=np.sum(d2[odd]**-r)/np.sum(d2[odd]**-s)
    grid=np.array([k for k in product(range(N),repeat=dim)if any(k)])
    result=[]
    for i in range(0,len(grid),48):
        angle=(2*np.pi/N)*(grid[i:i+48]@m.T)
        w=2*np.sin(.5*angle)**2
        result.extend((w@(d2**-r))/(w@(d2**-s)))
    result=np.array(result)
    modes=grid[np.abs(result-result.max())<=1e-10]
    assert len(modes)==1 and np.all(modes==N//2)
    assert result.min()>t0 and abs(result.max()-tM)<1e-11
    print('d / p / q',dim,p,q,'tau-zero',t0,'smallest finite grid',result.min(),'max',tM)


if __name__=='__main__':
    check(2,24,12,6,30)
    check(2,24,7.8,3.1,30)
    check(3,9,15,4.5,18)
    check(4,4,11,5,10)
