"""Rational tail and exact character checks for the normal-mode threshold."""
from pathlib import Path
import sys
from fractions import Fraction as F
from itertools import product

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from bounds import sums, sector_sums, fmt
from exact_shells import point, ONE, ZERO, powers


def cross_moments(R, orders):
    s = sums(R, orders)
    return {k: [b*(1-F(1,3**k)) for b in s[k][:2]] for k in orders}


def differences():
    params = [F(-3),F(-1),F(-1,3),F(0),F(1,3),F(1,2),F(3)]
    for a,b in product(params,repeat=2):
        z=(point(a),point(b),(point(a)*point(b)).conj())
        z2=[powers(v,2)[-1] for v in z]
        W=sum((v-ONE).norm() for v in z)
        A=sum((z[i]-z[j]).norm() for i in range(3) for j in range(i))
        W4=sum((v-ONE).norm() for v in z2)
        assert W<=9 and W-W4<=A
        s=sum(z,ZERO)
        assert A==9-s.norm()
        u=s[0]-1
        assert A-W+W4==12+s[1]**2-3*u*u


def main():
    R=48
    s=sums(R,(2,3,5,6))
    m=cross_moments(R,(4,7))
    zlo,zhi=m[7][0]/m[4][1],m[7][1]/m[4][0]
    astar=[s[6][0]/s[3][1],s[6][1]/s[3][0]]
    assert F(99523561,10**8)<zlo<zhi<F(99523562,10**8)
    assert F(999204,10**6)**6<zlo<zhi<F(999205,10**6)**6
    assert F(100909,10**5)**6<zlo/astar[1]<zhi/astar[0]<F(100911,10**5)**6
    assert astar[1]<zlo<zhi<1
    C,_=sector_sums(R)
    tail=F(4,3)**3/(4*R**4)
    finite=sum(F(n,6*Q**3) for Q,n in C.items() if Q>=7 and Q%3)
    c3min=zlo/3**4-F(1,3**7)
    assert c3min-F(1,4**4)-finite-tail>F(1,4000)
    assert F(8,81)*F(22,7)**2<1
    # Signs of the acoustic and quartic terms, and quadratic lift away from K.
    assert zlo*s[3][0]-s[6][1]>0
    assert astar[0]*s[2][0]-s[5][1]>0
    cKlo=(zhi*((F(3,2)*F(1,3**3))-F(1,2))*s[3][1]
           -((F(3,2)*F(1,3**6))-F(1,2))*s[6][0])/4
    cKhi=(zlo*((F(3,2)*F(1,3**3))-F(1,2))*s[3][0]
           -((F(3,2)*F(1,3**6))-F(1,2))*s[6][1])/4
    assert 0<cKlo<cKhi
    differences()
    print("tau_z x 10^8",fmt(zlo,zhi),"a_z/a* approx",float(zlo/astar[1])**(1/6))
    print("all nonzero normal frequencies negative at zero pressure")
    print("K quadratic coefficient x 10^8",fmt(cKlo,cKhi))
    print("shell gap above 1/4000; forty-nine exact character checks")


if __name__=="__main__":
    main()
