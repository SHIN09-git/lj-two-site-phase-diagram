"""Optional, nonrigorous: propose finite displacements with NumPy and SciPy.
No values calculated here are trusted by certify.py. Prints a symmetric half-profile.
"""
import sys
import numpy as np
from scipy.special import zeta
from math import comb

ld = np.longdouble
a = ld("0.9901936362873551871239629793405767931")
b = ld("0.8575328436905383558164736436138603970")
pi = np.arccos(ld(-1))

def polynomial(p):
    x = np.polynomial.Polynomial(np.array([0,1],dtype=ld))
    P = np.polynomial.Polynomial(np.array([1],dtype=ld))
    for j in range(1,p):
        P = P + x*(P-P.deriv())/(2*j-1)
    return P

def guess(M):
    n=2*M+1
    I,J=np.triu_indices(n)
    K=(J-I+1).astype(ld)
    outside=(I==0)|(J==n-1)
    h=np.where(outside)[0]
    last=np.where((I==0)&(J==n-1))[0][0]
    terms=[(2*p-1,comb(2*p-2,p-1)*pi*4**(1-p)*mu/a, polynomial(p))
             for p,mu in ((3,-2),(6,1))]
    z=np.zeros(n,dtype=ld)
    z[M]=ld(".11847")
    def grad(z):
        d=np.r_[ld(0), np.cumsum(z)]
        D=d[J+1]-d[I]
        H=K*b+D
        g=np.zeros(n,dtype=ld)
        delta=np.zeros(len(I),dtype=ld)
        for s,c,P in terms:
            u=s+1
            # Single-window DC. On the boundary add all longer arcs.
            delta+=(-s*c)*(K*b)**-u*np.expm1(-u*np.log1p(D/(K*b)))
            t=K[h]+1
            e=D[h]/b
            def dzeta(u,t,e):
                return zeta(u,(t+e).astype(float))-zeta(u,t.astype(float))
            delta[h]+=(-s*c)*b**-u*dzeta(u,t,e)
            # For full core, add k-n copies when k>n.
            v=float(D[last]/b)
            delta[last]+=(-s*c)*b**-u*(zeta(u-1,n+1+v)-zeta(u-1,n+1)
                          -(n+v)*zeta(u,n+1+v)+n*zeta(u,n+1))
            for k in range(1,13):
                ii=np.arange(1-k,n)
                A=np.maximum(ii,0); B=np.minimum(ii+k,n)
                hgt=k*b+d[B]-d[A]
                cross=(A<=M)&(B>M)
                f=0
                def fun(l,y):
                    X=2*pi*l*y/a
                    return 2*c*y**-u*np.exp(-X)*(X*P.deriv()(X)-(s+X)*P(X))
                for l in range(1,1+12//k):
                    f+=(-1)**(k*l)*(np.where(cross,(-1)**l,1)*fun(l,hgt)-fun(l,k*b))
                for r in range(k):
                    g+=f[k-1-r:k-1-r+n]
        dd=np.zeros(n+1,dtype=ld)
        np.add.at(dd,I,delta);np.add.at(dd,J+1,-delta)
        return g+np.cumsum(dd[:-1])
    for i in range(20):
        G=grad(z)
        z-=G/np.where(np.arange(n)==M,111,127)
        z=(z+z[::-1])/2
        if np.max(np.abs(G))<1e-16:break
    print("Approx residual:",float(np.max(np.abs(grad(z)))),file=sys.stderr)
    return z[M:]

if __name__=='__main__':
    for v in guess(int(sys.argv[1]) if len(sys.argv)>1 else 320):
        print(np.format_float_positional(v,precision=24,unique=False,fractional=True))
