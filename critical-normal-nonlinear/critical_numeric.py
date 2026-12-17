"""Slow K-envelope energy with and without in-plane relaxation."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from numeric import lattice


def sample(d,N,relax):
    ij,v,Q,H,K=d
    r=Q.astype(float)
    col=(ij[:,0]+ij[:,1])%3
    cross=r[col!=0]
    E={s:np.sum(cross**-s)for s in (4,5,7,8)}
    T={s:np.sum(r**-s)for s in (3,6)}
    tz=E[7]/E[4]
    a=tz**(1/6)
    ap=6*a**-9*E[4]
    B=a**-16*(3.5*E[8]-2*tz*E[5])
    L=12*a**-14*(19/8*T[6]-5/4*tz*T[3])
    k=(2*np.pi/N)*np.array([1.,1/np.sqrt(3)])
    Kappa=np.linalg.norm(k)
    e=k/Kappa
    h=N**(-2/3)
    P=0. if not relax else -3*ap*h*h/(4*L*Kappa)
    t=2*np.pi*np.arange(N)[None,:]/N
    phase_v=v@k
    along=v@e
    colors=np.array([0.,1.,-1.])
    H0=a*a*r
    S=0.
    for j in range(0,len(r),64):
        z=slice(j,j+64)
        phase=t+phase_v[z,None]
        p=P*(np.sin(2*phase)-np.sin(2*t))
        u=2*a*along[z,None]*p
        for c in range(3):
            w=h*(colors[(col[z]+c)%3,None]*np.cos(phase)-colors[c]*np.cos(t))
            dQ=(u+p*p+w*w)/H0[z,None]
            l=np.log1p(dQ)
            coeff1=H0[z,None]**-6
            coeff2=H0[z,None]**-3
            f=coeff1*np.expm1(-6*l)-2*coeff2*np.expm1(-3*l)
            f-=6*(coeff2-coeff1)*u/H0[z,None]
            S+=np.sum(f)/(6*N)
    pred=27/4*B-((9/16)*ap**2/L if relax else 0.)
    return S/h**4,pred,P


if __name__=="__main__":
    d=lattice(25)
    for N in (60,120,240,480,960,1920):
        base=sample(d,N,False)
        move=sample(d,N,True)
        print(N,'fixed u [value,limit]',base[:2],'relaxed [value,limit,pmax]',move)
        assert 0<move[0]<base[0]
    assert abs(move[0]/move[1]-1)<.02
    assert abs(base[0]/base[1]-1)<.02
