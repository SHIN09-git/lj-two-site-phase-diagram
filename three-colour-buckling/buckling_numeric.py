"""Three-colour stationary branch and an independent 9x9 atomistic Fourier check."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'phonon-stability'))
from numeric import lattice


def moments(data):
    ij,v,Q,_,_=data
    Q=Q.astype(float)
    sel=Q[np.sum(ij,axis=1)%3!=0]
    return ({s:np.sum(Q**-s) for s in (3,6)},
            {s:np.sum(sel**-s) for s in range(3,10)})


def branch(data,tau):
    ij,v,Q,_,_=data
    a=tau**(1/6)
    Q=a*a*Q[np.sum(ij,axis=1)%3!=0]
    def f(y):
        z=Q+y
        W=Q+4*y
        return np.sum((z**-4-z**-7)+2*(W**-4-W**-7))
    assert f(0)<0
    y=brentq(f,0,.30,xtol=1e-16)
    return a,np.sqrt(y)


def Hessian(data,a,h):
    ij,v,Q,_,_=data
    C=(ij[:,0]+ij[:,1])%3
    z = np.array([0,h,-h])
    Vs=a*v
    I=np.eye(3)
    H=[]
    for i in range(3):
        R=np.c_[Vs,z[(i+C)%3]-z[i]]
        d=np.sum(R**2,axis=1)
        t=d**-4-d**-7
        m=14*d**-8-8*d**-5
        H.append(12*(I*t[:,None,None]+m[:,None,None]*R[:,:,None]*R[:,None,:]))
    CH=[C==l for l in range(3)]
    pre=[]
    for i in range(3):
        block=[]
        for l in range(3):
            idx=CH[l]
            block.append((Vs[idx]/a,H[i][idx]))
        pre.append(block)
    def D(k):
        out=np.zeros((9,9),dtype=complex)
        for i in range(3):
            for l in range(3):
                j=(i+l)%3
                V,t=pre[i][l]
                phase=np.expm1(1j*(V@k))
                out[i*3:(i+1)*3,i*3:(i+1)*3]+=np.sum(t,axis=0)
                out[i*3:(i+1)*3,j*3:(j+1)*3]-=np.einsum("n,nij->ij",1+phase,t)
        assert np.max(abs(out-out.conj().T))<5e-12
        return (out+out.conj().T)/2
    def gradient(axis):
        G=np.zeros((9,9),dtype=complex)
        for i in range(3):
            for c in range(3):
                j=(i+c)%3
                V,t=pre[i][c]
                G[i*3:(i+1)*3,j*3:(j+1)*3] -= 1j*np.einsum("n,nij->ij",V[:,axis],t)
        assert np.max(abs(G-G.conj().T))<5e-12
        return (G+G.conj().T)/2
    return D,gradient


def main():
    base=lattice(44)
    z,x=moments(base)
    tc=x[7]/x[4]
    B=3.5*x[8]-2*tc*x[5]
    C=-28/3*x[9]+10/3*tc*x[6]
    az=tc**(1/6)
    alpha=12*(19/8*z[6]-5/4*tc*z[3])*az**-14
    sub=9*az**-2*x[4]**2/B
    print("flat L modulus",alpha,"softening",sub,"relaxed limit",alpha-sub)
    mrad=216*az**-16*B
    mang=-324*az**-18*C
    V=np.tile([1.,0,0],3)/np.sqrt(3)
    R=np.array([[0.,0,0],[0,0,1],[0,0,-1]]).ravel()/np.sqrt(2)
    T=np.array([[0.,0,-2],[0,0,1],[0,0,1]]).ravel()/np.sqrt(6)
    for d in [1e-2,1e-3,1e-4]:
        a,h=branch(base,tc-d)
        D,grad=Hessian(base,a,h)
        S=D(np.array([0.,0]))
        vr=(R@S@R).real
        va=(T@S@T).real
        assert min(vr,va)>0
        G=grad(0)
        mix=abs(V@G@R)
        phase=abs(V@G@T)
        amp=h*h/(az*az*d)
        print("delta",d,"h",h,"h^2 scaled",amp,"radial/h^2",vr/h**2,
              "angular/h^4",va/h**4,"modulus loss",mix**2/vr,"phase linear",phase)
        assert phase < 1e-11
        if d==1e-4:
            assert abs(amp-x[4]/(6*B))<1e-3
            assert abs(vr/h**2/mrad-1)<.003 and abs(va/h**4/mang-1)<.003
            assert abs(mix*mix/vr/sub-1)<.005
        small=[min(np.linalg.eigvalsh(D(np.array([q,0]))))
            for q in (1e-3,.01,.1)]
        assert min(small)>0


if __name__=='__main__':
    main()
