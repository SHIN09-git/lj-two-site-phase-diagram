"""Rational bounds for the all-wave triangular Mie normal threshold."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from bounds import sector_sums

SCALE=10**11


def atanh_log(y):
    # Bounds for 2 atanh(y), y in [0,1/3].
    n=12
    lo=sum(2*y**(2*j+1)/(2*j+1) for j in range(n))
    hi=lo+2*y**(2*n+1)/((2*n+1)*(1-y*y))
    return lo,hi


def qlog(q):
    k=q.bit_length()-1
    a,b=atanh_log(F(1,3))
    c,d=atanh_log(F(q-2**k,q+2**k))
    return F((k*a+c)*SCALE//1,SCALE),F(-(-(k*b+d)*SCALE//1),SCALE)


def cells():
    R=32
    C,_=sector_sums(R)
    l3=qlog(3)[0]
    D={q:qlog(q)[1] for q in C}
    m4=(sum(F(n,q**4)*D[q] for q,n in C.items() if q%3)
        +6*F(4,3)**4/(5*R**5))/6
    m3=(sum(F(n,q**3)*D[q] for q,n in C.items())
        +6*F(4,3)**3/(3*R**3))/sum(F(n,q**3) for q,n in C.items())
    assert m4<F(1,100) and m3<F(2,25) and l3>1
    b={4:1,7:F(9,8)}
    # log(Q)<=sqrt(Q) and 6j points on layer j give 64/R^3.
    H=(sum(F(n,6)*b.get(q,q)*F(3,q)**4*D[q]
          for q,n in C.items() if q>=4 and q%3)+F(64,R**3))/(l3-F(1,100))
    assert H<F(19,20)
    print('mean log Q upper on E_4 / Z_3:',float(m4),float(m3))
    print('relative shell deficit sum upper:',float(H),' < 19/20')


def add(*a):
    return tuple(map(sum,zip(*a)))


def mul(a,b):
    x,y=a; u,v=b
    return (x*u-y*v,x*v+y*u)


def conj(a):
    return a[0],-a[1]


def orbit_tests():
    T=[(F(1-j*j,1+j*j),F(2*j,1+j*j)) for j in (F(i,5) for i in range(-10,11))]
    count=0; sharp=F(0)
    for X,Y in product(T,repeat=2):
        V=[X,Y,conj(mul(X,Y))]
        x,y=add(*V)
        W=6-2*x; W3=9-x*x-y*y
        U7=6-sum(mul(mul(a,a),conj(b))[0] for i,a in enumerate(V) for j,b in enumerate(V) if i!=j)
        assert W-U7==(x*x+y*y-3)*x-2*x*x+2*y*y
        assert W-U7<=F(9,8)*W3
        if W3: sharp=max(sharp,(W-U7)/W3)
        count+=1
    # Boundary expression maximizes at p=-1/4, exactly 9/8.
    p=F(-1,4)
    x=2*p*p+2*p-1
    r=5+16*p**3-12*p
    assert F(9,8)*(9-r)==(r-3)*x+2*r-4*x*x
    print(count,'exact Q=7 orbit tests; max on grid',float(sharp),'exact sharp 9/8')


if __name__=='__main__':
    cells()
    orbit_tests()
