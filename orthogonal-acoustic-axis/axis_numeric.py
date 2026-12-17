"""Direct axial root tests, independent from the heat elasticity proof."""
from itertools import product
import numpy as np


def trial(L,p,q,R):
    a=np.array(L)
    v=np.array(list(product(range(-R,R+1),repeat=len(L))))
    v=v[np.any(v,axis=1)]
    Q=(v*v)@(a*a)
    s,r=(q+2)/2,(p+2)/2
    r0=(v*v).T@(Q**-r);s0=(v*v).T@(Q**-s)
    X=r0/s0; zero=(a*a)@r0/((a*a)@s0)
    for i in range(len(L)-1):
        if L[i]<L[i+1]: assert X[i]>X[i+1]
        else: assert np.isclose(X[i],X[i+1],rtol=0,atol=3e-14)
    assert X[-1]<zero<X[0]
    c=2*np.sin(v*.004/2)**2
    D=c.T@(zero*Q**-s-Q**-r)
    assert D[0]<0<D[-1]
    print(L,p,q,'axial roots',X,'trace pressure root',zero,'longwave signs',np.sign(D))


if __name__=='__main__':
    trial([1.,1.1],12,6,52)
    trial([1.,1.00001],8.1,3.1,52)
    trial([1.,1.17,1.17],14,5.55,13)
    trial([1.,1.06,1.21,1.29],11,5.15,8)
