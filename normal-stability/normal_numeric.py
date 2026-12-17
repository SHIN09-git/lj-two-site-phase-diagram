"""Independent finite-truncation illustrations; not the global certificate."""
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from numeric import lattice
from normal_bounds import cross_moments


def normal(q,data,k,tau):
    ij,v,Q,_,_ = data
    w=2*np.sin((v@k)/2)**2
    return np.sum(w*(tau*q**-4-q**-7))


def direct(a,h,data,N,j):
    ij,v,Q,_,_=data
    x=np.array([(r,n) for r in range(N) for n in range(N)],dtype=int)
    k=2*np.pi*j/N
    u=h*(np.cos((x@k)[:,None]+(ij@k)[None,:])-np.cos((x@k)[:,None]))
    d2=a*a*Q
    # Divide the exact energy difference by h^2, without subtracting nearby floats.
    z=u*u/d2[None,:]
    change=d2[None,:]**-6*np.expm1(-6*np.log1p(z))-2*d2[None,:]**-3*np.expm1(-3*np.log1p(z))
    return np.sum(change)/(len(x)*h*h)


def main():
    a=.997
    N=9
    j=np.array([3,3])
    basis=np.array([[1,0],[-.5,np.sqrt(3)/2]])
    K=np.linalg.solve(basis,2*np.pi*j/N)
    d=lattice(8)
    expected=.5*12*a**-14*normal(d[2].astype(float),d,K,a**6)
    for h in [1e-2,1e-3,1e-4]:
        measured=direct(a,h,d,N,j)
        print("direct curvature",h,measured,"predicted",expected)
    assert abs(measured-expected)<5e-6

    d=lattice(60)
    q=d[2].astype(float)
    c=cross_moments(60,(4,7))
    t=float(sum(c[7])/sum(c[4]))
    for e in [np.array([1.,0]),np.array([0.,1])]:
        vals=[normal(q,d,K+h*e,t)/h**2 for h in [.06,.03,.015]]
        print("K coefficient (finite sample)",vals)
        assert abs(vals[-1]-.04308)<2e-4
    for loc in [[0,1e-3],[4/9,4/9],[1/5,1/3],[1/3,1/3]]:
        w=np.linalg.solve(basis,2*np.pi*np.array(loc))
        on=normal(q,d,w,t)
        zero=normal(q,d,w,np.sum(q**-6)/np.sum(q**-3))
        print("reciprocal coords",loc,"t_z and t_*",on,zero)
        assert on > -1e-10 and zero < 0


if __name__=="__main__":
    main()
