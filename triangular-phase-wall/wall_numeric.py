"""Direct atomistic energy of the fixed-amplitude, near-onset phase wall."""
from math import comb
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from numeric import lattice


def geometry(R):
    ij,v,Q,H,K=lattice(R)
    q=Q.astype(float)
    col=(ij[:,0]+ij[:,1])%3
    cross=q[col!=0]
    E={s:np.sum(cross**-s)for s in range(3,12)}
    tz=E[7]/E[4]
    az=tz**(1/6)
    theta=2*np.pi/3*(ij[:,0]+ij[:,1])
    e=np.array([np.sqrt(3)/2,.5])
    w=(v@e)**2
    dK=6*az**-14*np.sum((tz*q**-4-q**-7)*w*np.cos(theta))
    C=az**-18*(-28/3*E[9]+10/3*tz*E[6])
    assert dK>0>C
    return ij,q,col,cross,tz,dK,C


def wall(g,h,M=16):
    ij,Q,col,cross,tz,dK,C=g
    normal_spacing=np.sqrt(3)/2
    # Set a so that a uniform three-colour height (0,h,-h) is stationary.
    def force(a):
        q=a*a*cross
        return np.sum((q+h*h)**-4-(q+h*h)**-7+2*((q+4*h*h)**-4-(q+4*h*h)**-7))
    a=brentq(force,tz**(1/6)-.04,tz**(1/6),xtol=1e-14)
    decay=18*np.sqrt(-C/dK)
    step=decay*h*h*normal_spacing
    n=int(np.ceil(M/step))
    idx=np.arange(-n,n+1)
    def height(m):
        phi=(2/3)*np.arctan(np.exp(np.clip(step*m,-100,100)))
        b=np.array([0.,1.,-1.])
        d=np.array([-2.,1.,1.])/np.sqrt(3)
        return h*(np.cos(phi)[...,None]*b+np.sin(phi)[...,None]*d)
    z=height(idx)
    b=h*np.array([0.,1.,-1.])
    squares=(np.roll(z,1,axis=1)-z)**2
    bulk=(np.roll(b,1)-b)**2
    local=0.
    # Linear and quadratic terms in d^2 give phase-independent local energies.
    for j in range(3,9):
        coeff=((-1)**j/6)*np.sum(
            comb(5+j,j)*(a*a*cross)**(-6-j)-2*comb(2+j,j)*(a*a*cross)**(-3-j))
        local+=coeff*np.sum(squares**j-bulk[None,:]**j)
    gradient=0.
    for p in range(0,len(Q),32):
        sl=slice(p,p+32)
        shifted=height(idx[None,:]+ij[sl,0,None])
        D2=(a*a*Q[sl])[:,None]
        for i in range(3):
            j=(i+col[sl])%3
            d=shifted[np.arange(len(j)),:,j]-z[None,:,i]
            d0=z[:,j].T-z[None,:,i]
            q=D2+d0*d0
            change=np.log1p((d*d-d0*d0)/q)
            gradient+=np.sum(q**-6*np.expm1(-6*change)-2*q**-3*np.expm1(-3*change))/6
    target=(8/3)*np.sqrt(-dK*C)/normal_spacing
    return (local+gradient)/h**4,local/h**4,gradient/h**4,target,2*n+1


if __name__=='__main__':
    g=geometry(24)
    for h in (.045,.027,.020,.015,.011,.0075):
        z=wall(g,h)
        print('h',h,'wall/h^4 / local / gradient / limit / rows',z)
    assert abs(z[0]/z[3]-1)<.012
    assert abs(z[1]/z[2]-1)<.04
