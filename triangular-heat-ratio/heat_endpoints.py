"""Rational proofs for constants in the small/large heat parameter tails."""
from fractions import Fraction as F
from math import factorial,nextafter,inf
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from bounds import sector_sums


def expo(x,n=110):
    # Pointwise rational exponential enclosure.
    if x<0:
        a,b=expo(-x,n)
        return 1/b,1/a
    assert x<n+2
    t=a=F(1)
    for j in range(1,n+1):
        t=t*x/j
        a+=t
    return a,a+(t*x/(n+1))/(1-x/(n+2))


def elo(x): return expo(F(x))[0]
def ehi(x): return expo(F(x))[1]


def atan_b(x):
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(28))
    return a,a+x**57/57


def constants():
    a,b=atan_b(F(1,5));c,d=atan_b(F(1,239))
    A,B=16*a-4*d,16*b-4*c
    assert F(nextafter(3.141592653589793,-inf))<A<B<F(nextafter(3.141592653589793,inf))
    assert elo(A*A/18)>F(5,3)
    assert F(1571,500)**33/factorial(33)<F(1,10**18)
    assert F(5,4)**22/factorial(24)<F(1,10**19)
    assert 19*2752+15000<70000
    assert F(4,3)**5/128<F(1,25) and F(3**5,64)/(1-F(1,25))<5
    assert F(11,10)**6*F(61,100)**16<F(1,2)
    print('pi bracket, Taylor, both geometry normalization and tail constants exact')


def small_heat():
    z=F(8);M=70000
    assert F(3)/elo(z)+M*z*z/elo(3*z)<F(1,10)
    assert M*z*z/elo(2*z)<F(3,5)
    assert M*z/elo(2*z)<2
    assert M*z*z/elo(31*z/16)<1
    assert F(9,20)*elo(15*z/16)>F(36,5)*z
    assert min(x*elo((1-x)*z) for x in (F(1,16),F(81,100)))>F(18,5)
    assert F(M,2)/elo(2*z)<F(1,125)
    assert F(13,50)*(1-F(13,50))>F(19,100)
    assert (2-F(13,50))**2>3
    assert F(5,24)-F(5,24)**2/2-F(1,7)-F(1,32)>F(1,100)
    a0=F(104,25);a=F(1);min_gap=F(1000)
    while a<a0:
        b=min(a0,a+F(1,50))
        low=(1-b/8)*elo(-b*b/32)*(elo(-b)+2*elo(a/2))
        g=low-3-b*b/500
        assert g>0,(float(a),float(b),float(g))
        min_gap=min(min_gap,g)
        a=b
    assert F(24,25)*elo(F(37,100)*a0)>3+a0*a0/500
    assert F(24,25)*F(37,100)**2>F(2,500)
    print('small heat time: pointwise scalar slack positive, central-a margin',float(min_gap))


def large_heat():
    R=10; C,_=sector_sums(R); q=F(2,5)
    j=R+1;Q0=(3*j*j+3)//4
    tail=2*j**5*q**(Q0-3)
    assert F(j+1,j)**5*q**16<F(1,2)
    u=sum(F(n,6)*(l-1)*q**(l-1) for l,n in C.items() if l%3)+tail
    B={4:1,7:F(9,8)}
    v=sum(F(n,6)*B.get(l,l)*(l-1)*q**(l-3) for l,n in C.items() if l>=4 and l%3)+tail
    assert u<F(1,4) and v<F(7,4)
    print('large heat time: conditional mean-1 <=',float(u),'and deficit/<Q3> <=',float(v*F(4,7)))


if __name__=='__main__':
    constants()
    small_heat()
    large_heat()
