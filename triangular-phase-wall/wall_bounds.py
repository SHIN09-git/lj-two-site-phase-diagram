"""Rational bounds on the trial-wall tension and width coefficients."""
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phonon-stability'),str(ROOT/'normal-stability')]
from bounds import sums
from normal_bounds import cross_moments


def main():
    s=sums(56,(3,6))
    E=cross_moments(56,(4,6,7,9))
    tlo,thi=E[7][0]/E[4][1],E[7][1]/E[4][0]
    a,b=F(999204355,10**9),F(999204356,10**9)
    assert a**6<tlo<thi<b**6
    c=F(1,2)-F(3,2*3**3)
    d=F(1,2)-F(3,2*3**6)
    K=[(d*s[6][0]-c*thi*s[3][1])/4,(d*s[6][1]-c*tlo*s[3][0])/4]
    C=[F(28,3)*E[9][0]-F(10,3)*thi*E[6][1],
       F(28,3)*E[9][1]-F(10,3)*tlo*E[6][0]]
    T=[F(256,27)*12*b**-32*K[0]*C[0],F(256,27)*12*a**-32*K[1]*C[1]]
    W=[a**4*12*K[0]/(324*C[1]),b**4*12*K[1]/(324*C[0])]
    assert F(134706,10000)**2<T[0]<T[1]<F(134708,10000)**2
    assert F(663,10**5)**2<W[0]<W[1]<F(666,10**5)**2
    print('per reference length, trial wall prefactor in (13.4706,13.4708)')
    print('width times h^2 in (0.00663,0.00666), width defined as inverse exponential slope')


if __name__=="__main__":
    main()
