"""Read every finite reciprocal-grid mode of a symmetric radial cut."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from numeric import lattice


def position(data,N):
    ij,v,Q,A,B = data
    r=Q.astype(float)
    pos=(ij[:,0]%N)*N+(ij[:,1]%N)
    def transform(weights):
        K=np.bincount(pos,weights=weights,minlength=N*N).reshape(N,N)
        return K.sum()-np.fft.fft2(K).real
    for a in [A,B]:
        vals=[transform(a[:,i,j]) for i,j in [(0,0),(0,1),(1,1)]]
        yield np.stack([vals[0],vals[1],vals[1],vals[2]],axis=-1).reshape(N,N,2,2)
    yield transform(r**-7)
    yield transform(r**-4)


def solve(d,N):
    A,B,S,T=position(d,N)
    B[0,0]=np.eye(2)
    inv=np.linalg.inv(np.linalg.cholesky(B))
    t=np.linalg.eigvalsh(inv@A@inv.swapaxes(-1,-2))[:,:,0]
    t[0,0]=np.inf
    T[0,0]=1
    u=S/T
    u[0,0]=-np.inf
    return t,u


def near_K(N):
    g=np.arange(N)
    D=np.zeros((N,N),dtype=bool)
    # Check using threefold-scaled reciprocal coordinates, plus period aliases.
    for center in (N,2*N):
        for a in (-3*N,0,3*N):
            for b in (-3*N,0,3*N):
                u,v=3*g[:,None]-center+a,3*g[None,:]-center+b
                q=u*u+u*v+v*v
                D |= q == (0 if N%3==0 else 3)
    return D


def main():
    d=lattice(180)
    r=d[2].astype(float)
    cross=r[(d[0][:,0]+d[0][:,1])%3!=0]
    z=np.sum(r**-6)/np.sum(r**-3)*1.9
    t=np.sum(cross**-7)/np.sum(cross**-4)
    for N in [2,3,4,5,6,7,8,9,10,11,12,16,22,32,64,65,127,128,255,256,257,511,512]:
        A,B=solve(d,N)
        amin,bmax=A.min(),B.max()
        actA=set(map(tuple,np.argwhere(np.abs(A-amin)<1e-9)))
        actB=np.abs(B-bmax)<1e-9
        star={(1%N,0),(-1%N,0),(0,1%N),(0,-1%N),(1%N,-1%N),(-1%N,1%N)}
        predB=near_K(N)
        if N>=16:
            assert actA==star and np.array_equal(actB,predB)
        print('N',N,'in-plane scaled',round((amin-z)*N*N,8),'first agreed',actA==star,
              'normal scaled',round((t-bmax)*N*N,8),'first agreed',np.array_equal(actB,predB))
    print('Finite radial cut and floating FFT: illustrations only.')


if __name__=='__main__':
    main()
