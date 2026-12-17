"""Odd grid parity check, truncated lattice; does not supply the asymptotic proof."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rectangular-finite-aspect-bias'))
from finite_aspect_numeric import Model,threshold,predict
import numpy as np
from math import pi


def raw(M,h):
    t,H,C=M.raw(h)
    Q=M.mm+h*h*M.nn
    P=np.array([M.mm/Q,h*h*M.nn/Q,h*M.mn/Q])
    B=(Q**-4*(8*P-np.array([[1.],[1.],[0.]]))).T
    return t,H,B


def moments(M,h):
    t,H,B=raw(M,h)
    alt=1-2*(M.m%2)
    dx=-2*(M.m%2)@B[:,1]
    cx=.5*(M.mm*alt)@H[:,1]
    cy=.5*(M.nn*alt)@H[:,1]
    assert min(dx,cx,cy)>0
    return dx,cx,cy,pi*pi*cx/dx


def cut(M,h,N,ix,relax):
    t,H,B=raw(M,h)
    k=pi-pi/N
    w=2*np.sin(M.m*k/2)**2
    slope=-w@B[:,1]
    delta=(w@H[:,1])/slope
    assert slope>0 and delta>0
    if relax:H=H+delta*B
    Z=[]
    for c in H.T:
        f=np.bincount(ix,c,minlength=N*N).reshape(N,N)
        Z.append(np.sum(c)-np.fft.fft2(f).real)
    x,y,z=Z
    g=(x+y-np.hypot(x-y,2*z))/2
    g[0,0]=np.inf;g[N//2,0]=np.inf;g[N//2+1,0]=np.inf
    return g.min(),delta


def main():
    M=Model(78)
    h,t,rho,a,b,ang,qua=threshold(M)
    dx,cx,cy,K=moments(M,h)
    print('dX / curvatures x,y / relaxed tau prefactor / aspect increment prefactor',
          dx,cx,cy,K,b*K/a)
    for N in [33,65,129,257,513]:
        ix=(M.m%N)*N+(M.n%N)
        delta=cut(M,h,N,ix,True)[1];v=N*N*delta
        assert abs(v/K-1)<.03
        rs=[]
        for relax in [False,True]:
            l,r=h,1.012
            assert cut(M,l,N,ix,relax)[0]>0 and cut(M,r,N,ix,relax)[0]<0
            for i in range(32):
                mid=(l+r)/2
                if cut(M,mid,N,ix,relax)[0]>0:l=mid
                else:r=mid
            rs.append((l+r)/2)
        assert rs[1]>rs[0]
        print(N,'N^2 tau relaxation',v,'N^2 h increment',N*N*(rs[1]-rs[0]),
              'free h shift',rs[1]-h,'without relaxation',rs[0]-h)


if __name__=='__main__':
    main()
