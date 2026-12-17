"""Exact directional interval and toy arithmetic checks; no irrationality claim."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rectangular-inplane-window'))
from window_rational import plus,neg,mul,div

S=10**17


def shape_moments(R,u,K):
    h,g=F(10105963,10**7),F(10105966,10**7)
    sums=[[0,0] for j in range(5)]
    for m in range(R+1):
        for n in range(R+1):
            if m==n==0:continue
            m2=m*m;n2=n*n
            Q0=m2+h*h*n2;Q1=m2+g*g*n2
            D=Q1**-u,Q0**-u
            px=F(m2)/Q1,F(m2)/Q0
            Cx=K*px[0]-1,K*px[1]-1
            Cy=K*(1-px[1])-1,K*(1-px[0])-1
            I=[]
            for a,b in (Cx,Cy):
                I.append((a*D[a<0],b*D[b>=0]))
            W=(1+(m!=0))*(1+(n!=0))
            for j,(w,i) in enumerate(((W*m2//2,0),(W*n2//2,0),(W*m2//2,1),(W*n2//2,1),(2*W*(m%2),1))):
                l,r=I[i]
                sums[j][0]+=(l*w*S)//1
                sums[j][1]+=-(-(r*w*S)//1)
    E1=(K-1)*F(4,(2*u-4)*R**(2*u-4))
    E2=(K-1)*F(16,(2*u-2)*R**(2*u-2))
    return [(F(l,S)-(E2 if j==4 else E1),F(r,S)+(E2 if j==4 else E1))
            for j,(l,r) in enumerate(sums)]


def angle():
    A=shape_moments(80,7,14);B=shape_moments(80,4,8)
    tau=div(A[4],B[4])
    Lx,Tx,Ty,Ly=[plus(a,neg(mul(tau,b))) for a,b in zip(A[:4],B[:4])]
    assert min(x[0] for x in (Lx,Tx,Ty,Ly))>0
    x=div(mul(Lx,Ty),mul(Tx,Ly))
    assert F(1,5)**4<x[0]<x[1]<F(4,5)**4
    print('exact interval of slope to the fourth power',float(x[0]),float(x[1]))


def toy(rho,N):
    j=isqrt(N);n=(rho*j+F(1,2))//1
    cap=(rho-F(n,j))**2+F(j*j,N*N)
    U=isqrt((cap*N*N)//1)
    return min(((rho-F((rho*m+F(1,2))//1,m))**2+F(m*m,N*N),m) for m in range(1,U+1))


def examples():
    for N in (1024,4096,16384):
        x,m=toy(F(3,7),N)
        assert m==7 and x==F(49,N*N)
    w=10**20
    P=F(isqrt(5*w*w)-w,2*w)
    for N in (2**8,2**10,2**12,2**14,2**16):
        v,m=toy(P,N)
        assert F(1,100)<v**3*N**4<F(3)
    print('rational exact-ray and bounded-growth-quotient surrogate checks (toy slopes)')


if __name__=='__main__':
    angle()
    examples()
