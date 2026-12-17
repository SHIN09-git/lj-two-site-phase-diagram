"""Discrete exact checks of the identities used by the shell estimates."""
from fractions import Fraction as F
from itertools import product


class C(tuple):
    def __new__(cls, x, y=0):
        return tuple.__new__(cls, (F(x),F(y)))

    def __add__(a,b):
        return C(a[0]+b[0],a[1]+b[1])

    def __sub__(a,b):
        return C(a[0]-b[0],a[1]-b[1])

    def __mul__(a,b):
        return C(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

    def conj(a):
        return C(a[0],-a[1])

    def norm(a):
        return a[0]**2+a[1]**2


ONE=C(1)
ZERO=C(0)


def point(t):
    return C((1-t*t)/(1+t*t),2*t/(1+t*t))


def powers(x,n):
    p=[ONE]
    for _ in range(n): p.append(p[-1]*x)
    return p


def check():
    params = [F(-3),F(-1),F(-1,3),F(0),F(1,5),F(1,2),F(2)]
    count=0
    for s,t in product(params,repeat=2):
        a,b = point(s),point(t)
        z = (a,b,(a*b).conj())
        powz = [powers(w,6) for w in z]
        w = [(u-ONE).norm() for u in z]
        W=sum(w)
        herm=2*(w[0]*w[1]+w[1]*w[2]+w[2]*w[0])-sum(x*x for x in w)
        v=(z[0]-ONE)*(z[0]*z[1]-ONE).conj()
        assert herm == 4*v[1]**2
        B=sum((z[i]-z[j]).norm() for i in range(3) for j in range(i))
        S=sum(z,ZERO)-C(3)
        assert B == 3*W-S.norm() <=3*W-W*W/4
        for p,q in product(range(7),repeat=2):
            if p==q==0:
                continue
            X,Y = ([row[k]-ONE for row in powz] for k in (p,q))
            x,y=sum(X,ZERO),sum(Y,ZERO)
            assert 3*x[1]**2 <= x[0]**2 and 3*y[1]**2 <= y[0]**2
            assert (x*y.conj())[0]>=0
            P=sum((X[i]-Y[j]).norm() for i in range(3) for j in range(3) if i!=j)/2
            manual=(sum(a.norm() for a in X)+sum(a.norm() for a in Y)
                    +sum((a*b.conj())[0] for a,b in zip(X,Y))-(x*y.conj())[0])
            assert P==manual<=(p*p+p*q+q*q)*W
            count+=1
    print(count,'exact orbit checks on rational unit characters')


if __name__=='__main__':
    check()
