"""Separate direct real-power shell sums for triangular normal dispersion."""
import numpy as np


def main():
    R=48
    m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
    Q=m*m-m*n+n*n
    keep=(Q>0) & (np.maximum.reduce([abs(m),abs(n),abs(m-n)])<=R)
    m,n,Q=m[keep],n[keep],Q[keep].astype(float)
    rng=np.random.default_rng(12)
    random=rng.uniform(-np.pi,np.pi,(1200,2))
    K=np.full((1,2),2*np.pi/3)
    shifts=rng.normal(size=(96,2))*np.repeat([.02,.002,.0002],32)[:,None]
    k=np.concatenate((K,-K,random,K+shifts,-K+shifts,shifts))
    H=2*np.sin((k[:,[0]]*m+k[:,[1]]*n)/2)**2
    ix=(m+n)%3!=0
    for p,q in [(6.0001,6),(6.25,6),(12,6),(23,6.1),(11.5,9.8)]:
        r,s=(p+2)/2,(q+2)/2
        a,b=Q**-r,Q**-s
        root=(H@a)/(H@b)
        low=np.sum(a*Q)/np.sum(b*Q)
        high=sum(a[ix])/sum(b[ix])
        assert np.allclose(root[:2],high,rtol=3e-14,atol=1e-14)
        # Use expm1 and log1p for sign tests arbitrarily near p=q.
        # The two signed sums avoid subtracting nearly equal rounded quotients.
        de=np.expm1(-(r-s)*np.log(Q))
        def coeff(w):
            ell=np.log1p(np.dot(w,de)/sum(w))
            return -b*np.exp(ell)*np.expm1(-(r-s)*np.log(Q)-ell)
        Dz=H[2:]@coeff(b*ix)
        Ds=H@coeff(b*Q)
        assert Dz.min()>0 and Ds.max()<0, (p,q,Dz.min(),Ds.max())
        print('p / q',p,q,'long-wave',low,'K',high,'min non-K at K threshold',Dz.min(),'max nonzero at zero pressure',Ds.max())


if __name__=='__main__':
    main()
