"""Exact shell matrix identity and dimensionless exponent comparison."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triangular-mie-normal-threshold'))
from mie_normal_bounds import qlog,sector_sums,mul,conj

I=(F(1),F(0),F(1))
P=[(1,0,0),(F(1,4),-F(1,4),F(3,4)),(F(1,4),F(1,4),F(3,4))]


def combine(*v):
    return tuple(sum(w[j]*c for w,c in v) for j in range(3))


def checks():
    R=48
    C,_=sector_sums(R)
    l3,u3=qlog(3); l4,u4=qlog(4)
    T=(sum(F(n,q**3)*qlog(q)[1] for q,n in C.items() if q>=4)
       +6*F(4,3)**3/(3*R**3))/6
    assert T<F(11,250)
    assert 1<l3 and u3<F(11,10) and 1<l4 and u4<F(7,5)
    assert u3/54+u4/128<F(1,25)
    u0,v0=F(1,27),F(1,64)
    H=F(20,6)*u0*u3+F(400,8)*(F(2,5)+u0/3)*T
    assert H<1+u0+v0
    assert (u0*u3+T)/2<F(43,1000)<F(3,20)
    print('tail log moment upper',float(T),'derivative certificate term',float(H),' < ',float(1+u0+v0))
    X=[(F(1-j*j,1+j*j),F(2*j,1+j*j)) for j in (F(k,6) for k in range(-10,11))]
    n=0
    for x,y in product(X,repeat=2):
        z=conj(mul(x,y)); w=[2-2*j[0] for j in (x,y,z)]
        W=sum(w); b=[w[(j+1)%3]*w[(j+2)%3] for j in range(3)]
        T=sum(b); u=[2*W-3*w[j]-b[j] for j in range(3)]
        assert all(t>=0 for t in u) and sum(u)==3*W-T
        D1=combine((I,F(3,4)*W),*( (p,-t) for p,t in zip(P,w)))
        D3=combine((I,-sum(u)/4),*( (p,t) for p,t in zip(P,u)))
        assert D3==combine((D1,3),(I,T/4),*((p,-t) for p,t in zip(P,b)))
        if W: assert T>=W*W/4
        n+=1
    print(n,'exact orbit-matrix identities')


if __name__=='__main__':
    checks()
