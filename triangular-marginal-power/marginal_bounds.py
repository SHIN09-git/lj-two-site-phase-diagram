"""Rational safety margins for the explicitly certified q-2 strip."""
from fractions import Fraction as F


def main():
    e=F(1,10000)
    assert F(4,3)**3*F(5,4)*6<18
    assert F(4,3)**2*F(3,2)*6==16
    assert F(4,3)**3<F(8,5)**2
    assert F(2,1)**10<F(9,4)**2*3**5
    assert F(81,32)/F(22,7)**2>F(1,4)
    assert F(5,48)>F(1,10)
    ax=F(170)*F(5,4)*e
    assert F(1,10)-F(1,20)-ax>F(1,50)
    assert F(3,22)>F(1,10)
    assert F(5,4)*e*260<F(1,24)
    assert 20*F(4,3)**3*101<3/e
    assert F(3,8)+F(8,5)<F(5,64)/F(1,100)
    print('q-2 <= 1e-4: small-wave signed margin',float(F(1,10)-F(1,20)-ax),
          'finite-wave prefactor margin',float(F(1,24)-F(5,4)*e*260))
    print('acoustic ratio below normal for p<=6; strict H decrease near 2 and increase above 6')


if __name__=='__main__':
    main()
