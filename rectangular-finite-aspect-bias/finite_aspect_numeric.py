"""Finite BZ spectrum vs the Diophantine bias; all numbers are diagnostics."""
from math import atan,atan2,pi
import numpy as np


class Model:
    def __init__(self,R):
        m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
        keep=(m!=0)|(n!=0)
        self.m=m[keep];self.n=n[keep]
        self.mm=self.m*self.m;self.nn=self.n*self.n;self.mn=self.m*self.n
        self.W=np.array([self.mm/2,self.nn/2,self.mn,2*(self.m%2)])
    def raw(self,h,derivative=False):
        mm,nn,mn=self.mm,self.nn,self.mn
        Q=mm+h*h*nn
        P=np.array([mm/Q,h*h*nn/Q,h*mn/Q])
        I=np.array([[1.],[1.],[0.]])
        A=Q**-7*(14*P-I); B=Q**-4*(8*P-I)
        U=self.W@A.T;V=self.W@B.T
        t=U[3,1]/V[3,1]
        H=(A-t*B).T; C=U-t*V
        if not derivative:return t,H,C
        d=2*h*nn/Q
        Ph=np.array([-P[0]*d,P[0]*d,mn/Q*(1-2*P[1])])
        Ah=-7*A*d+14*Q**-7*Ph
        Bh=-4*B*d+8*Q**-4*Ph
        tp=self.W[3]@(Ah[1]-t*Bh[1])/V[3,1]
        Ch=self.W@(Ah-t*Bh-tp*B).T
        Ct=-V
        return t,H,C,Ch,Ct
    def cut(self,h,N,ix=None):
        t,H,C=self.raw(h)
        if ix is None:ix=(self.m%N)*N+(self.n%N)
        Z=[]
        for c in H.T:
            f=np.bincount(ix,c,minlength=N*N).reshape(N,N)
            Z.append(sum(c)-np.fft.fft2(f).real)
        x,y,z=Z
        g=(x+y-np.hypot(x-y,2*z))/2
        g[0,0]=np.inf;g[N//2,0]=np.inf
        p=np.unravel_index(g.argmin(),g.shape)
        return g[p],tuple(min(j,N-j) for j in p)


def coeff(C):
    return C[0,0],C[1,0],C[0,1],C[1,1],C[2,2]


def gain(C):
    Lx,Tx,Ty,Ly,C=coeff(C)
    return np.sqrt(Lx*Ly)+np.sqrt(Tx*Ty)+C


def acoustic(C,e):
    Lx,Tx,Ty,Ly,C=coeff(C)
    x,y=e
    return np.array([[Lx*x*x+Tx*y*y,C*x*y],[C*x*y,Ty*x*x+Ly*y*y]])


def threshold(M):
    l,r=1.010595,1.010598
    for _ in range(48):
        h=(l+r)/2
        if gain(M.raw(h)[2])>0:l=h
        else:r=h
    h=(l+r)/2
    t,H,C,Ch,Ct=M.raw(h,True)
    Lx,Tx,Ty,Ly,cc=coeff(C)
    rho=(Lx*Ty/(Tx*Ly))**.25
    e=np.array([1.,rho])/np.hypot(1,rho)
    z,U=np.linalg.eigh(acoustic(C,e));p=U[:,0]
    ang=(2*(np.sqrt(Lx*Ty)+np.sqrt(Tx*Ly))*e[0]*e[1])**2 / z[1]
    a=-(p@acoustic(Ch,e)@p)
    b=-(p@acoustic(Ct,e)@p)
    q=(-1/24)*(M.m*e[0]+M.n*e[1])**4@H
    qua=q@[p[0]**2,2*p[0]*p[1],p[1]**2]
    assert abs(z[0])<1e-9 and min(ang,a,b,qua)>0
    return h,t,rho,a,b,ang,qua


def predict(N,rho,ang,qua):
    z=4*pi*pi*qua/N**2
    j=max(1,int(np.sqrt(N)))
    n=max(1,round(j*rho))
    th=atan(rho)
    bound=ang*(atan2(n,j)-th)**2+z*(j*j+n*n)
    U=int(np.sqrt(bound/z))+1
    m,n=np.meshgrid(np.arange(1,U+1),np.arange(1,U+1))
    C=ang*(np.arctan2(n,m)-th)**2+z*(m*m+n*n)
    ij=np.unravel_index(C.argmin(),C.shape)
    assert C[ij]<=bound
    return C[ij],(int(m[ij]),int(n[ij]))


def selected_large(M,N,h,rho,a,ang,qua):
    g,winner=predict(N,rho,ang,qua)
    z=4*pi*pi*qua/N**2
    U=int(np.sqrt(3*g/z))+1
    m,n=np.meshgrid(np.arange(1,U+1),np.arange(1,U+1))
    cost=ang*(np.arctan2(n,m)-atan(rho))**2+z*(m*m+n*n)
    I=cost<=3*g
    p=np.column_stack((m[I],n[I]))
    k=p*(2*pi/N)
    w=2*np.sin((k[:,[0]]*M.m+k[:,[1]]*M.n)/2)**2
    def eval(h):
        Y=w@M.raw(h)[1]
        z=(Y[:,0]+Y[:,1]-np.hypot(Y[:,0]-Y[:,1],2*Y[:,2]))/2
        j=z.argmin()
        return z[j],tuple(map(int,p[j]))
    l,r=h,h+2*g/a
    assert eval(l)[0]>0 and eval(r)[0]<0
    for j in range(25):
        mid=(l+r)/2
        if eval(mid)[0]>0:l=mid
        else:r=mid
    d=(l+r)/2-h
    print(N,'selected direct roots / model',format(d,'.9g'),format(g/a,'.9g'),
          'ratio',format(d*a/g,'.6g'),'direct selected',eval((l+r)/2)[1],'model',winner)


def main():
    M=Model(88)
    h,t,rho,a,b,ang,qua=threshold(M)
    print('direct sums h_c / tau_c / slope / a / b / angular / quartic',h,t,rho,a,b,ang,qua)
    for N in [32,48,64,96,128,192,256,384,512]:
        g,k=predict(N,rho,ang,qua)
        ix=(M.m%N)*N+(M.n%N)
        l,r=h,min(1.012,h+4*g/a+1e-7)
        assert M.cut(l,N,ix)[0]>0 and M.cut(r,N,ix)[0]<0,(N,l,r)
        for j in range(22):
            mid=(l+r)/2
            if M.cut(mid,N,ix)[0]>0:l=mid
            else:r=mid
        d=(l+r)/2-h
        _,kk=M.cut((l+r)/2,N,ix)
        print(N,'collision bias',format(d,'.9g'),'model',format(g/a,'.9g'),
              'ratio',format(d*a/g,'.6g'),'full grid mode',kk,'model mode',k)
    for N in [1024,2048,8192,32768,131072]:
        selected_large(M,N,h,rho,a,ang,qua)


if __name__=='__main__':
    main()
