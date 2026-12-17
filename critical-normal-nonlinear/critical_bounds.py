"""Rational determinant margin after the optical/acoustic energy relaxation."""
from pathlib import Path
from fractions import Fraction as F
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phonon-stability'),str(ROOT/'normal-stability')]
from bounds import sums,fmt
from normal_bounds import cross_moments


def main():
    Z=sums(48,(3,6))
    E=cross_moments(48,(4,5,7,8))
    t=(E[7][0]/E[4][1],E[7][1]/E[4][0])
    A=(12*(F(19,8)*Z[6][0]-F(5,4)*t[1]*Z[3][1]),
       12*(F(19,8)*Z[6][1]-F(5,4)*t[0]*Z[3][0]))
    B=(F(7,2)*E[8][0]-2*t[1]*E[5][1],F(7,2)*E[8][1]-2*t[0]*E[5][0])
    ratio=(9*t[0]**2*E[4][0]**2/(A[1]*B[1]),
           9*t[1]**2*E[4][1]**2/(A[0]*B[0]))
    assert F(47,100)<ratio[0]<ratio[1]<F(48,100)
    assert A[0]>76 and B[0]>9
    print('coupling squared / acoustic times quartic, x 10^8',fmt(*ratio))


if __name__=="__main__":
    main()
