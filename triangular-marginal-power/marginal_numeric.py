"""Illustrative crossover numbers and finite wave checks (not the proof)."""
from math import pi,sqrt
import numpy as np
import mpmath as mp

mp.mp.dps=45


def z(u):
    return 6*mp.zeta(u)*mp.power(3,-u)*(mp.zeta(u,mp.mpf(1)/3)-mp.zeta(u,mp.mpf(2)/3))


def E(u):
    return -mp.expm1(-u*mp.log(3))*z(u)


def main():
    rho=2/mp.sqrt(3);A=2*mp.pi*rho
    E2=E(mp.mpf(2));C=8*A/(3*E2)
    L1=mp.pi/(3*mp.sqrt(3))
    Lp=(mp.stieltjes(1,mp.mpf(2)/3)-mp.stieltjes(1,mp.mpf(1)/3))/3-mp.log(3)*L1
    B=6*(mp.euler*L1+Lp)
    d=(8*B+3*A-4*A*mp.diff(E,mp.mpf(2))/E2)/(3*E2)-mp.mpf(2)/3
    print('near-marginal critical p epsilon and constant offset',float(C),float(d))
    m,n=np.meshgrid(np.arange(-22,23),np.arange(-22,23))
    Q=m*m-m*n+n*n
    ok=(Q>0)&(np.maximum.reduce((abs(m),abs(n),abs(m-n)))<=22)
    m,n,Q=m[ok],n[ok],Q[ok].astype(float)
    V=np.column_stack((m-n/2,np.sqrt(3)*n/2))
    P=np.column_stack((V[:,0]**2,V[:,0]*V[:,1],V[:,1]**2))/Q[:,None]
    I=np.array([1.,0,1.])
    rng=np.random.default_rng(11)
    phase=rng.uniform(-pi,pi,(240,2))
    k=rng.normal(size=(80,2))*1e-4
    w=2*np.sin((np.concatenate((phase,k))@np.stack((m,n)))/2)**2
    for eps in ['0.0001','0.00005','0.00001']:
        e=mp.mpf(eps);q=2+e
        H=(3*q+2)*z(q/2)/E((q+2)/2)
        p0=(H-2)/3
        # The gap to the true crossing is exponentially small here, since p is large.
        so=E((q+2)/2)
        for delta in [-1,1]:
            p=p0*(1+mp.mpf(delta)/100)
            t=(3*p+2)*z(p/2)/((3*q+2)*z(q/2))
            K=E((p+2)/2)/so
            assert (t>K)==(delta>0)
            p,q0=float(p),float(q)
            AA=(Q**(-(p+2)/2))[:,None]*((p+2)*P-I)
            BB=(Q**(-(q0+2)/2))[:,None]*((q0+2)*P-I)
            Y=w@(AA-float(t)*BB)
            l=(Y[:,0]+Y[:,2]-np.hypot(Y[:,0]-Y[:,2],2*Y[:,1]))/2
            assert l.min()>0
        print('epsilon',eps,'leading crossing estimate',float(p0),'p epsilon',float(p0*e),
              'residual after first two terms',float(p0-C/e-d))


if __name__=='__main__':
    main()
