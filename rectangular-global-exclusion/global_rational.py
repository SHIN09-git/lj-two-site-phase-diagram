"""Rational constants for the analytic large-aspect half-line."""

from fractions import Fraction as F


def zs(u,R=24):
    a=sum(F((1+(m!=0))*(1+(n!=0)),(m*m+n*n)**u)
          for m in range(R+1) for n in range(R+1) if m or n)
    return a,a+F(8,(2*u-2)*R**(2*u-2))


def main():
    a,b=zs(4);c,d=zs(7)
    assert b<F(22,5) and d<F(101,25)
    # At tau=0, the two shortest odd-m axial neighbors contribute -4.
    assert 26*(d-4)<4
    E=F(2)/(b-2)
    assert E>F(4,5)>F(7,32)
    pi=F(314,100)
    ratio=(35*pi/128)/(5*pi/16+F(5,7))
    assert ratio>F(1,2) and 13*F(5,7)**6<F(12,5)
    print('square Z4 / Z7 upper',float(b),float(d))
    print('normal X lower bound',float(E),'long-row geometric ratio lower',float(ratio),
          'maximal repulsive row factor',float(13*F(5,7)**6))


if __name__=='__main__':
    main()
