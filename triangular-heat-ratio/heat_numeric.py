"""Direct shell sums for the triangular heat-ratio derivative and Mie root."""
from math import pi
import numpy as np


def main():
    R=56
    m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
    Q=m*m-m*n+n*n
    G=(Q>0)&(np.maximum.reduce((abs(m),abs(n),abs(m-n)))<=R)
    m,n,Q=m[G],n[G],Q[G].astype(float)
    ik=(m+n)%3!=0; Qlog=np.log(Q)
    rng=np.random.default_rng(166)
    k0=rng.uniform(-pi,pi,(620,2))
    cone=rng.normal(size=(90,2))*np.repeat([.025,.007,.0015],30)[:,None]
    X=np.vstack((k0,2*pi/3+cone,-2*pi/3+cone,cone))
    w=2*np.sin((X[:,[0]]*m+X[:,[1]]*n)/2)**2
    for q in [.21,.4,.47,.6,.68,.72,.76]:
        a=q**Q; nu=np.dot(Q[ik],a[ik])/sum(a[ik])
        v=w@((Q-nu)*a)
        assert v.min()>0,(q,v.min())
        print('heat nome',q,'positive minimum sampled signed derivative',v.min())
    for p,q in [(2.011,2.01),(3.8,2.3),(5.1,4.3),(12.,5.99),(11,6.4)]:
        s=(q+2)/2;d=(p-q)/2
        a=Q**-s
        ld=np.log1p(np.dot(a[ik],np.expm1(-d*Qlog[ik]))/sum(a[ik]))
        c=-np.exp(ld)*a*np.expm1(-d*Qlog-ld)
        v=w@c
        assert v.min()>0,(p,q,v.min())
        print('physical powers',p,q,'K root',np.exp(ld),'minimum sampled at K root',v.min())


if __name__=='__main__':
    main()
