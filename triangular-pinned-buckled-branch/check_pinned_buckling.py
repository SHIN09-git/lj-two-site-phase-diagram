import numpy as np
H0=np.arange(-16,17)
m,n=np.meshgrid(H0,H0); keep=(m!=0)|(n!=0);m=m[keep];n=n[keep]
X=m-n/2;Y=np.sqrt(3)*n/2
color=(m+n)%3
term=[(1.1,.9),(.17,2.3)]
for a in [.85,1.25]:
    for h in [.035,.019]:
        heights=np.array([-h,0,h])
        D=heights[2]-heights[(2+color)%3]
        Q=a*a*(X*X+Y*Y)
        kap=sum(2*A*t*np.sum(D*np.exp(-t*(Q+D*D)))/h for A,t in term)
        assert kap>0
        rows=[]
        for c in range(3):
            j=(c+color)%3; d=heights[c]-heights[j]
            assert abs(kap*heights[c]-sum(2*A*t*np.sum(d*np.exp(-t*(Q+d*d))) for A,t in term))<2e-14
            v=np.stack([a*X,a*Y,-d],axis=1); H=0
            for A,t in term:
                H=H+2*A*t*np.exp(-t*(Q+d*d))[:,None,None]*(2*t*v[:,:,None]*v[:,None,:]-np.eye(3)[None,:,:])
            rows.append((j,H))
        vals=[]
        for k in [0,h*h/13,h*h/2,2*h*h,h/4,h,0.3]:
            for phi in [0,.57,1.18]:
                phase=np.exp(1j*k*(m*np.cos(phi)+n*np.sin(phi)))
                M=np.zeros((9,9),dtype=complex)
                for c,(j,H) in enumerate(rows):
                    M[3*c:3*c+3,3*c:3*c+3]+=np.sum(H,axis=0)
                    M[3*c+2,3*c+2]+=kap
                    for d in range(3):
                        ii=j==d
                        M[3*c:3*c+3,3*d:3*d+3]-=np.sum(phase[ii,None,None]*H[ii],axis=0)
                assert np.linalg.norm(M-M.T.conj())<1e-12
                e=np.linalg.eigvalsh((M+M.T.conj())/2)
                if not k:
                    assert max(abs(e[:2]))<1e-11 and 0<e[2]<e[3]
                    vals.append((e[2]/h**4,e[3]/h**2))
                else:
                    assert e[0]>0,(a,h,k,phi,e)
        v,w=vals[0]
        assert 1e-2<v<1e4 and 1e-2<w<1e4
print('84 independent dynamical matrices and four true buckled Gaussian equilibria pass')
