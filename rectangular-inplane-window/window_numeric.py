"""Direct BZ check and sound-direction diagnostics. Not the all-mode proof."""
from math import atan,degrees
import numpy as np


R=55
m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
keep=(m!=0)|(n!=0)
m,n=m[keep],n[keep];ms=m*m;ns=n*n;mn=m*n
W=np.array([ms/2,ns/2,mn,2*(m%2),2*(n%2)])


def raws(h):
    Q=ms+float(h*h)*ns
    P=np.array([ms/Q,h*h*ns/Q,h*mn/Q])
    I=np.array([[1.],[1.],[0.]])
    A=(Q**-7*(14*P-I)).T; B=(Q**-4*(8*P-I)).T
    return A,B,W@A,W@B


def ac(M):
    Lx,Tx,Ty,Ly,C=M[0,0],M[1,0],M[0,1],M[1,1],M[2,2]
    G=np.sqrt(Lx*Ly)+np.sqrt(Tx*Ty)+C
    r=(Lx*Ty/(Tx*Ly))**.25
    direction=np.array([1.,r])/np.hypot(1,r)
    return G,direction


def vals(A,B,t,k):
    k=np.atleast_2d(k)
    w=2*np.sin((k[:,[0]]*m+k[:,[1]]*n)/2)**2
    T=w@(A-t*B)
    return (T[:,0]+T[:,1]-np.hypot(T[:,0]-T[:,1],2*T[:,2]))/2


def main():
    rng=np.random.default_rng(21)
    random=rng.uniform(0,np.pi,(310,2))
    nonzero=np.concatenate((random,[[np.pi,np.pi],[0,np.pi],[np.pi,0]]))
    for h in [1.,1.005,1.0105,1.0105963,1.0105966,1.0115]:
        A,B,U,V=raws(h)
        tX=U[3,1]/V[3,1];tY=U[4,0]/V[4,0]
        G,_=ac(U-tX*V)
        if h>1:assert tX>tY
        assert vals(A,B,tX-1e-4,[np.pi,0])[0]<-1e-4
        if G<0:
            _,d=ac(U-tX*V)
            z=vals(A,B,tX,d*.0015)[0]
            assert z<0
            print(h,'X first allowed, but oblique long wave already negative',z,'G',G)
            continue
        l,r=tX,1.54
        for j in range(52):
            mid=(l+r)/2
            if ac(U-mid*V)[0]>0:l=mid
            else:r=mid
        tU=(l+r)/2
        _,d=ac(U-tU*V)
        test=np.vstack((nonzero,np.array([.004,.008,.016,.032])[:,None]*d))
        assert vals(A,B,tX,test).min()>-3e-12
        assert vals(A,B,tU,test).min()>-3e-12
        assert vals(A,B,tU+1e-4,d*.001)[0]<0
        print(h,'tX / tU',tX,tU,'phase sound ray (deg)',degrees(atan(d[1]/d[0])),
              'positive width',tU-tX)


if __name__=='__main__':
    main()
