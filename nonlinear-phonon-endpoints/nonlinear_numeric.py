"""Literal all-pair energies for soft-mode mixtures and long-wave trial cells."""
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'square-phonon-counterexample'),str(ROOT/'phonon-stability')]
from square_numeric import data as square_data
from numeric import lattice


def central_square(w,d,u,v):
    x,y,Q,A,B=d
    loss=0.
    for sj in (-1,1):
        for si in (-1,1):
            dx=2*sj*u*(y%2)
            dy=2*si*v*(x%2)
            t=(2*x*dx+2*y*dy+dx**2+dy**2)/Q
            c=np.log1p(t)
            val=Q**-6*np.expm1(-6*c)-2*w*Q**-3*np.expm1(-3*c)
            loss+=.125*np.sum(val)
    return loss


def large_cell(v,tau,kvec,N):
    Q=np.sum(v*v,axis=1).astype(float)
    m=np.linalg.norm(kvec)
    e=kvec/m
    r=m/N
    eta=r**1.5
    e_v=v@e
    sin=lambda t: np.sin(t)+np.sin(2*t)/2
    ph=np.arange(N)[None,:]*2*np.pi/N
    add=0.
    for a in range(0,len(Q),64):
        j=slice(a,a+64)
        diff=eta/r*(sin(ph+r*e_v[j,None])-sin(ph))
        z=2*e_v[j,None]*diff
        w=np.log1p((z+diff*diff)/Q[j,None])
        value=(Q[j,None]**-6*np.expm1(-6*w)-
               2*tau*Q[j,None]**-3*np.expm1(-3*w)
               -(6*tau*Q[j,None]**-4-6*Q[j,None]**-7)*z)
        add+=np.sum(value)/(2*N)
    return eta/r,add,add/eta**3


def main():
    S=square_data(38)
    x,y,Q,A,B=S
    axis=x%2!=0
    tx=np.sum(A[axis,2])/np.sum(B[axis,2])
    su=(.5*A[:,0]@Q+A[:,1]@(x*y))/(.5*B[:,0]@Q+B[:,1]@(x*y))
    for h in [.025,.0125,.00625]:
        U=central_square(tx,S,h,0)/h**4
        V=central_square(tx,S,h,h)/h**4
        print("lower square quartic estimates",h,U,V)
    assert abs(U-52.802815)<.1 and abs(V+348.339264)<.5
    bonds=lattice(38)
    tu=1.9*np.sum(bonds[2].astype(float)**-6)/np.sum(bonds[2].astype(float)**-3)
    for name,d,t,k in [('square',np.c_[x,y],su,2*np.pi*np.array([1,1])),
                       ('triangle',bonds[1],tu,2*np.pi*np.array([1,1/np.sqrt(3)]))]:
        for n in (60,120,240,480):
            out=large_cell(d,t,k,n)
            assert out[1]<0
            print('upper',name,n,'displacement scale / energy / cubic ratio',out)


if __name__=='__main__':
    main()
