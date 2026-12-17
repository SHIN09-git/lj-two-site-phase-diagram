"""Square-cell finite-grid and literal pair-potential cross-checks."""
import numpy as np


def data(R):
    x,y=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1),indexing='ij')
    Q=x*x+y*y
    k=Q>0
    x,y,Q=x[k],y[k],Q[k].astype(float)
    G=np.stack((x*x,x*y,y*y),axis=1)/Q[:,None]
    A=(14*G-[1,0,1])/Q[:,None]**7
    B=(8*G-[1,0,1])/Q[:,None]**4
    return x,y,Q,A,B


def pairs(h,a,data):
    x,y,Q,*_=data
    sel=(x%2)!=0
    h0=a*a*Q[sel]
    p=(4*a*y[sel]*h+4*h*h)/h0
    m=(-4*a*y[sel]*h+4*h*h)/h0
    def changes(u):
        return h0**-6*np.expm1(-6*np.log1p(u))-2*h0**-3*np.expm1(-3*np.log1p(u))
    return np.sum(changes(p)+changes(m))/4


def fft_mode(tau,data,N):
    x,y,Q,A,B=data
    ids=(x%N)*N+y%N
    H=A-tau*B
    t=[]
    for j in range(3):
        w=np.bincount(ids,weights=H[:,j],minlength=N*N).reshape(N,N)
        t.append(w.sum()-np.fft.fft2(w).real)
    a,b,c=t
    mu=(a+c-np.hypot(a-c,2*b))/2
    mu[0,0]=np.inf
    return mu


def main():
    d=data(110)
    x,y,Q,A,B=d
    m=(x%2)!=0
    tx=np.sum(A[m,2])/np.sum(B[m,2])
    tu=(.5*np.dot(A[:,0],Q)+np.dot(A[:,1],x*y))/(.5*np.dot(B[:,0],Q)+np.dot(B[:,1],x*y))
    ta=.5*np.dot(A[:,0],y*y)/(.5*np.dot(B[:,0],y*y))
    w=1.4935
    a=w**(1/6)
    D=2*np.sum((A-w*B)[m,2])
    print('truncated acoustic range',ta,tu,'X crossing',tx,'normalized witness',D)
    for h in [.003,.001,.0002,.00004]:
        val=pairs(h,a,d)
        curvature=2*val/h**2
        print('alternating real-space displacement',h,'energy change',val,'secant curvature',curvature)
    assert curvature<0 and abs(curvature/(12*a**-14*D)-1)<1e-3
    for tau in (w,tx+.0001,tu-.0001,tu+.001):
        y=fft_mode(tau,d,96)
        spot=np.unravel_index(np.argmin(y),y.shape)
        print('all 9215 nonzero modes at tau',tau,'min',y[spot], 'index',spot)
        if tau in (tx+.0001,tu-.0001):
            assert min(y.ravel())>0
        else:
            assert min(y.ravel())<0


if __name__=='__main__':
    main()
