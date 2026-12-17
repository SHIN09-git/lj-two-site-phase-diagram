"""Exact signs for the three-colour bifurcation and relaxed acoustic modulus."""
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phonon-stability'),str(ROOT/'normal-stability')]
from bounds import sums, fmt
from normal_bounds import cross_moments


def main():
    s=sums(48,(3,6))
    x=cross_moments(48,(4,5,6,7,8,9))
    lo,hi=x[7][0]/x[4][1],x[7][1]/x[4][0]
    B=[F(7,2)*x[8][0]-2*hi*x[5][1], F(7,2)*x[8][1]-2*lo*x[5][0]]
    C=[-F(28,3)*x[9][1]+F(10,3)*lo*x[6][0],-F(28,3)*x[9][0]+F(10,3)*hi*x[6][1]]
    L=[12*(F(19,8)*s[6][0]-F(5,4)*hi*s[3][1]),
       12*(F(19,8)*s[6][1]-F(5,4)*lo*s[3][0])]
    T=[12*(F(5,8)*s[6][0]-F(1,4)*hi*s[3][1]),
       12*(F(5,8)*s[6][1]-F(1,4)*lo*s[3][0])]
    Z=[3*(lo*s[3][0]-s[6][1]),3*(hi*s[3][1]-s[6][0])]
    lost=[9*lo**2*x[4][0]**2/B[1],9*hi**2*x[4][1]**2/B[0]]
    assert 9<B[0]<B[1]<10 and -37<C[0]<C[1]<-36
    assert L[0]-lost[1]>38 and T[0]>20 and Z[0]>1
    factor=[x[4][0]/(6*B[1]),x[4][1]/(6*B[0])]  # h^2 / [a_z^2*(t_z-tau)]
    for name, inter in [('B0',B),('C0',C),('L',L),('T',T),('Z',Z),('relaxation subtracts',lost),
                        ('relaxed L',(L[0]-lost[1],L[1]-lost[0])),('amplitude factor',factor)]:
        print(name,"x 10^7 outward",fmt(*inter,7))
    # Newton recurrence, angular invariants, and exact coefficients:
    for i in range(-4,5):
        for j in range(-4,5):
            d=[i,j,-i-j]
            t=sum(x*x for x in d)
            P=(d[0]*d[1]*d[2])**2
            assert sum(x**4 for x in d)*2==t*t
            assert sum(x**6 for x in d)*4==t**3+12*P
            assert 54*P<=t**3
            assert (54*P==t**3)==(len(set(d))<3)


if __name__=="__main__":
    main()
