"""Independent locally deformed force sums and acoustic / corner simulations."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root, minimize_scalar

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from numeric import lattice


def pose(phi,gamma):
    Z=np.array([[np.cos(2*phi),np.sin(2*phi)],[np.sin(2*phi),-np.cos(2*phi)]])
    return np.cosh(gamma)*np.eye(2)+np.sinh(gamma)*Z


def acoustic(v,phi,gamma):
    w=v@pose(phi,gamma).T
    q=np.einsum('ni,ni->n',w,w)
    P=w[:,:,None]*w[:,None,:]/q[:,None,None]
    I=np.eye(2)
    A=(14*P-I)/q[:,None,None]**7
    B=(8*P-I)/q[:,None,None]**4
    M=[np.einsum('ni,nj,nkl->ijkl',v,v,X)/2 for X in [A,B]]
    def value(theta):
        e=np.array([np.cos(theta),np.sin(theta)])
        L,H=[np.einsum('i,j,ijkl->kl',e,e,X) for X in M]
        return eigh(L,H,eigvals_only=True)[0]
    return value


def find_acoustic(f):
    angles=np.arange(180)*np.pi/180
    ys=np.array([f(a) for a in angles])
    hits=np.flatnonzero((ys<=np.roll(ys,-1)) & (ys<=np.roll(ys,1)))
    out=[]
    for i in hits:
        a=angles[i]
        opt=minimize_scalar(f,bounds=(a-.02,a+.02),method='bounded',
                            options={'xatol':1e-12})
        out.append((opt.fun,opt.x%np.pi))
    return sorted(out)


def normal(v,phi,gamma,K):
    w=v@pose(phi,gamma).T
    q=np.einsum('ni,ni->n',w,w)
    A,B=q**-7,q**-4
    def value(k):
        y=v@k
        W=1-np.cos(y)
        R,T=A@W,B@W
        den=np.sin(y)
        return R/T, (v.T@((A-R/T*B)*den))/T
    rr=root(lambda k:value(k)[1],K,tol=1e-11)
    assert rr.success and np.linalg.norm(rr.x-K)<.1
    return value(rr.x)[0],rr.x


def main():
    ij,v,Q,_,_=lattice(74)
    W=Q.astype(float)
    Z={s:np.sum(W**-s)for s in (3,6)}
    c6=np.cos(6*np.arctan2(v[:,1],v[:,0]))
    M3=np.sum(c6/W**3); M6=np.sum(c6/W**6)
    tc=1.9*Z[6]/Z[3]
    L=7.68*Z[6]/Z[3]
    M=(7*M6-2.5*tc*M3)/(1.25*Z[3])
    K=np.array([2*np.pi/3,2*np.pi/np.sqrt(3)])
    t,_=normal(v,0,0,K)
    for phi in [0,np.pi/12,np.pi/6]:
        degrees=180/np.pi
        for h in (1e-4,2e-5):
            measured=find_acoustic(acoustic(v,phi,h))
            a=(measured[0][0]-tc)/h
            pred=min(-L*np.cos(2*(s-phi))-M*np.cos(4*s+2*phi)
                         for s in np.linspace(0,np.pi,36001))
            tz,k=normal(v,phi,h,K)
            un=np.array([-np.cos(2*phi),np.sin(2*phi)])
            dr=(k-K)/h
            c=(tz-t)/(h*h)
            print('phi deg',phi*degrees,'shear',h,'in-plane slope',round(a,8),
                  'soft angles',[round(x*degrees,4) for y,x in measured if y-measured[0][0]<1e-10],
                  'corner slope',round(dr@un,5),round(np.linalg.det(np.vstack([un,dr])),5),
                  'normal curvature',round(c,5))
            assert abs(a-pred)<.03 and abs(dr@un-183.645)<4 and abs(c-190.508)<4
            if phi==np.pi/6:
                xs=[x for y,x in measured if y-measured[0][0]<1e-10]
                assert len(xs)==2 and abs(sum(xs)-2*phi)<1e-4


if __name__=='__main__':
    main()
