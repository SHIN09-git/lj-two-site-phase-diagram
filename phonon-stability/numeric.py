"""Independent real-space curvature check and a non-certifying dispersion sample."""
import numpy as np



def lattice(R):
    ij = np.array([(i,j) for i in range(-R,R+1)
                   for j in range(max(-R,i-R),min(R,i+R)+1) if i or j], dtype=int)
    x,y=ij.T
    v=np.stack([x-y/2,y*np.sqrt(3)/2],axis=1)
    rho2=x*x-x*y+y*y
    I=np.eye(2)
    P=v[:,:,None]*v[:,None,:]/rho2[:,None,None]
    H = (14*P-I)/rho2[:,None,None].astype(float)**7
    K = (8*P-I)/rho2[:,None,None].astype(float)**4
    return ij,v,rho2,H,K


def D(data,k,tau):
    ij,v,Q,H,K=data
    w=2*np.sin((v@k)/2)**2
    return np.einsum("n,nij->ij",w,H-tau*K)


def classical_energy(data,a,N,indices,p,h):
    ij,v,Q,H,K = data
    z=np.array([(i,j) for i in range(N) for j in range(N)])
    # All pairs with each allowed displacement; divide by two for orientation.
    f=2*np.pi/N
    qphase=(z@indices)*f
    rphase=(ij@indices)*f
    u=h*(np.cos(qphase[:,None]+rphase[None,:])-np.cos(qphase[:,None]))
    d2=(a*a*Q[None,:]+2*a*u*(v@p)[None,:]+u*u)
    orig=a*a*Q
    V=d2**-6-2*d2**-3
    V0=orig**-6-2*orig**-3
    return np.sum(V-V0)/(2*len(z))


def main():
    a=1.06
    N=9
    p=np.array([.6,.8])
    j=np.array([1,2],dtype=int)
    basis=np.array([[1,0],[-.5,np.sqrt(3)/2]])
    k=np.linalg.solve(basis,2*np.pi/N*j)
    v8=lattice(8)
    target=p@D(v8,k,a**6)@p*12*a**-14/2
    for h in (1e-3,1e-4,1e-5):
        actual=(classical_energy(v8,a,N,j,p,h)+classical_energy(v8,a,N,j,p,-h))/h**2
        print('pair-energy curvature',h,actual,'relative difference',actual/target-1)
    assert abs(actual/target-1)<1e-5

    data=lattice(112)
    Q=data[2]
    tc=1.9*np.sum(Q.astype(float)**-6)/np.sum(Q.astype(float)**-3)
    for theta in [0,np.pi/18,np.pi/6]:
        e=np.array([np.cos(theta),np.sin(theta)])
        vals=[]
        for z in [.3,.15,.075,.0375]:
            v=np.linalg.eigvalsh(D(data,z*e,tc))
            vals.append([round(v[0]/z**4,8),round(v[1]/z**2,8)])
            assert min(v)>0
        print('theta°, critical [soft/k^4, hard/k^2]',round(theta*180/np.pi),vals)
        assert np.linalg.eigvalsh(D(data,.015*e,tc*1.001))[0]<0
    coarse=lattice(35)
    pts=[np.linalg.solve(basis,2*np.pi*np.array([i,j])/40) for i in range(40)
         for j in range(40) if i or j]
    for tau in (tc*.99,tc,tc*1.02):
        y=np.array([np.linalg.eigvalsh(D(coarse,k,tau))[0]for k in pts])
        print('coarse grid, tau/tc',tau/tc,'min',y.min(),'negative count',np.sum(y<0))
    print('Floating illustrations only. No use of the grid in the proof.')


if __name__=='__main__':
    main()
