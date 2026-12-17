"""Rational constants for the two rigorous exponent regimes."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phonon-stability'))
from bounds import sector_sums


def main():
    C,_=sector_sums(32)
    E4=sum(F(n,q**4) for q,n in C.items() if q%3)+6*F(4,3)**4/(6*32**6)
    assert E4<F(61,10)
    L=18-20*F(258,1000)
    lam=F(4,3)*E4**2/(6*L)
    assert lam<F(13,20)
    e=F(1,10000); d0=1/(4*e)
    assert 1/(3*e)-F(11,3)>d0
    assert 18/e-48>540
    assert F(528,5)*(1+e)<106
    assert (3+(11/d0))<4 and F(424,6)<71
    assert 20*(4+71)<1520 and 20*(4+71+F(11,1)/d0**2+F(71,1)/d0)<1600
    assert 20*(1+F(5,1)/d0+F(5,1)/d0)<60
    assert 20*(1+F(10,1)/d0+F(10,1)/d0**2)<80
    assert F(424,1)/d0<F(17,100)
    Q=1600*(7+F(60,1000))+F(17,100)*60+1520*F(30,1)/d0**2+(442+F(1520,1000))*80+F(8,3)*7*20
    assert Q<100000
    assert 10**5*2500**2 < 2**1247
    print('q>=6 uniform relaxation ratio upper',float(lam))
    print('marginal regime: monotonic error multiplier upper',float(Q),'and p lower',d0)
    print('asymptotic nonlinear/linear critical p multiplier',F(9,5))


if __name__=='__main__':
    main()
