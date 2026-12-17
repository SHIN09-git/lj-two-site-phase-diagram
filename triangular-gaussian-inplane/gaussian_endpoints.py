"""Rational checks for both Gaussian matrix heat-time tails."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'triangular-heat-ratio'),str(base/'phonon-stability')]
from heat_endpoints import elo,ehi,atan_b
from bounds import sector_sums

S=10**16


def small_time():
    z=F(16); ec=elo(z*3)
    # Real-space derivatives of exp(-z*distance^2), and four product derivatives.
    C4=6*28064*32+1000
    assert ehi(F(3465,1000))<32 and C4<6*10**6
    assert 6*28064*2**9*F(2,2**90)<1000  # all layers j>=2 after e^(-3z) is removed
    # L_z, its logarithmic slope c, and the isotropic W subtraction's coefficient.
    a0=6*3**3+12*3**3*2**7*F(1,2**96)
    b0=27+6*3**2*2**5*F(1,2**96)
    assert a0<170 and b0<28
    assert 170*z**4/ec<F(1,10)
    assert 6*10**6*z**4/(24*ec)<F(1,100)
    assert 6*10**9*z**4/ec<1
    # Tails in two away regions after exponentials common to both sides cancel.
    assert F(35,100)*elo(F(148,100))>F(3,2)
    assert 112*z**4/elo(2*z)<F(1,4) and 32*z**4/elo(2*z)<F(1,2)
    assert F(55,2800)*elo(F(36,100)*z)>2
    assert F(350*256,1)*F(10,9)*F(5600,55)/elo(F(113,100)*z)<F(1,5)
    assert F(55,2800)*elo(F(73,100)*z)-1>2000
    assert 8000/elo(2*z)<F(1,100)
    # Enclosures for reciprocal middle primitive and omitted lattice layers.
    assert F(2,1)*F(1,8)**15/factorial(15)<F(1,10**23)
    assert F(2,1)*F(1,2)**19/factorial(20)<F(1,10**20)
    assert 2*F(3,2)**26/factorial(27)<F(1,10**21)
    # R=3 symbol/field, R=4 scalar normalizer. Ratios are bounded
    # at their first omitted layer using the increasing quadratic gaps.
    ratio=F(1,1000)
    assert F(5,4)**9/elo(F(69,2))<ratio
    assert F(6*28064*4**9*2**4,1)/elo(44)/(1-ratio)<F(1,10**7)
    assert F(6*21*4**5,1)/elo(44)/(1-ratio)<F(1,10**13)
    assert F(6,5)**7/elo(F(99,2))<ratio
    assert 6*3*27*5**7*4*F(3,8)**112/(1-ratio)<F(1,10**21)
    assert F(3,2)**9/elo(40)<ratio
    assert F(2,2**90)>F(3,8)**89/(1-ratio)
    assert F(3,2)**5/elo(80)<ratio
    assert F(6*40*2**5,1)/elo(48)/(1-ratio)<1
    assert F(6)*(F(1733,1000)+F(1,4))**4+1<100
    assert F(6)*(F(1733,1000)+1)**4+1<350
    assert F(3,8)<F(1,2) and elo(1)>F(8,3)
    # Strict threshold for the range-reduced Taylor roundoff allowance.
    ln0=sum(F(2,3**(2*j+1)*(2*j+1)) for j in range(32))
    ln1=ln0+F(2,3**65*65)/(1-F(1,9))
    tilde=F(0.6931471805599453)
    assert max(abs(tilde-ln0),abs(tilde-ln1))<F(1,10**16)
    u=F(1,2**53)
    assert 2887*F(1,10**16)+2001*u < F(6,10**13)
    assert F(3,2)*(F(36,100)**17/F(factorial(17))+60*u+F(6,10**13))<F(2,10**12)
    assert (3-F(1733,1000)*F(3,4)-F(3,4)**2)>F(113,100)
    print('reciprocal analytic tail z>=16: constants all strict')


def A(t,C,R=8):
    ql,qh=1/ehi(t),1/elo(t)
    ql=F((S*ql)//1,S); qh=F(-(-(S*qh)//1),S)
    j=R+1;Q0=(3*j*j+3)//4
    out=[]
    for k in [1,2,3]:
        a=sum(c*Q**k*ql**(Q-1) for Q,c in C.items())
        b=sum(c*Q**k*qh**(Q-1) for Q,c in C.items())+12*j**(2*k+1)*qh**(Q0-1)
        out.append((a,b))
    return out


def plus(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
    c=[x*y for x in a for y in b]
    return min(c),max(c)
def div(a,b):
    assert b[0]*b[1]>0
    return mul(a,(1/b[1],1/b[0]))
def k(a):return a,a


def real_time():
    R=8;C,_=sector_sums(R);N=240
    u=[]
    a1=A(F(21,10),C)
    for j in range(N):
        l=F(21,10)+F(9,10)*j/N
        h=F(21,10)+F(9,10)*(j+1)/N
        a2=A(h,C)
        m,n,p=[(z[0],y[1]) for y,z in zip(a1,a2)]
        a1=a2
        t=l,h
        V=plus(mul(k(F(3,8)),mul(t,n)),neg(mul(k(F(1,4)),m)))
        Vp=plus(mul(k(F(3,8)),n),plus(neg(mul(k(F(3,8)),mul(t,plus(p,neg(n))))),mul(k(F(1,4)),plus(n,neg(m)))))
        ell=div(Vp,V)
        assert V[0]>0 and ell[0]>0
        w=elo(-2*h),ehi(-2*l)
        sigma=mul(w,plus(mul(plus(mul(k(F(9,2)),t),k(-1)),plus(k(2),ell)),k(-F(9,2))))
        b=mul(k(2),plus(k(1),neg(mul(t,ell))))
        g=plus(mul(k(4),sigma),neg(b))
        assert g[0]>0
        u.append(g[0])
    q=F(1,20);j=R+1;Q0=(3*j*j+3)//4
    V=sum(c*Q*Q*(Q-1)*q**(Q-1) for Q,c in C.items() if Q>=3)+12*j**7*q**(Q0-1)
    assert F(27,8)*V<F(3,2)
    a,_=atan_b(F(1,5));_,b=atan_b(F(1,239));p=16*a-4*b
    assert p*p*F(2,9)>F(21,10)
    print('real-space t=[2.1,3] minimum absorption margin',float(min(u)),
          '; t>=3 shell-1 sign margin',float(F(3,2)-F(27,8)*V))


if __name__=='__main__':
    small_time();real_time()
