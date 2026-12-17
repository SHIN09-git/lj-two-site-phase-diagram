"""Direct in-plane symbol near both Lennard-Jones and coalescing powers."""
import numpy as np


def main():
    R=56
    m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
    Q=m*m-m*n+n*n
    keep=(Q>0)&(np.maximum.reduce([abs(m),abs(n),abs(m-n)])<=R)
    m,n,Q=m[keep],n[keep],Q[keep].astype(float)
    V=np.array([m-n/2,np.sqrt(3)*n/2]).T
    P=np.column_stack((V[:,0]**2,V[:,0]*V[:,1],V[:,1]**2))/Q[:,None]
    rng=np.random.default_rng(20261218)
    k0=rng.uniform(-np.pi,np.pi,(348,2))
    th=np.arange(80)*np.pi/40
    unit=np.column_stack((np.cos(th),np.sin(th)))
    k=np.concatenate((k0,(.015*unit)@np.array([[1,-.5],[0,np.sqrt(3)/2]]),
                      (.04*unit)@np.array([[1,-.5],[0,np.sqrt(3)/2]])))
    H=2*np.sin((k[:,[0]]*m+k[:,[1]]*n)/2)**2
    logQ=np.log(Q)
    iz=(m+n)%3!=0
    for p,q in [(6.0001,6),(6.5,6),(7.8,6),(12,6),(17.1,7.3),(27,16)]:
        ds=p-q
        b=Q**(-(q+2)/2)
        de=np.expm1(-ds*logQ/2)
        def mean(w): return np.log1p(np.dot(w,de)/np.sum(w))
        lz,l0=mean(b*iz),mean(b*Q)
        lc=np.log1p(3*ds/(3*q+2))+l0
        tau=np.exp(lc)
        assert lz<lc
        D=b*(de-np.expm1(lc))
        B=b*(ds+(p+2)*de-(q+2)*np.expm1(lc))
        c=H@np.column_stack((B*P[:,0]-D,B*P[:,1],B*P[:,2]-D))
        eigmin=(c[:,0]+c[:,2]-np.hypot(c[:,0]-c[:,2],2*c[:,1]))/2
        assert eigmin.min()>0,(p,q,eigmin.min())
        c1=ds-(q+2)*np.expm1(lc)
        if p==6.0001: assert c1>0
        print('p / q',p,q,'a_z / a_*',np.exp((lz-l0)/ds),'a_c / a_*',np.exp((lc-l0)/ds),
              'b1 / (p-q)',c1/ds,'min eigenvalue at endpoint',eigmin.min())


if __name__=='__main__':
    main()
