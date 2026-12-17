"""Exact constants for the two analytic ends of the acoustic-normalized heat ratio."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triangular-heat-ratio'))
from heat_endpoints import elo,atan_b,sector_sums


def large_t():
    R=10;C,_=sector_sums(R);q=F(2,5);j=R+1;K=(3*j*j+3)//4
    tail=12*j**5*q**K
    low=sum(n*k*q**k for k,n in C.items())
    high=sum(n*k*k*q**k for k,n in C.items())+tail
    assert high/low<3
    print('large t: Q-weighted mean upper at q=.4',float(high/low))


def small_t():
    z=F(12);M=70000;M4=2*10**6
    assert M*z**3/elo(3*z)<F(1,10)
    assert 18*(16*14**3+112*14**2+156*14+24)+20784*F(3**7,128)/(1-F(1,16))<M4
    assert F(4,3)**7/128<F(1,16)
    away=1-(1+z/16)/elo(z/16)-6*(1+3*z/4)/elo(3*z/4)-24*(1+4*z)/elo(4*z)
    near=F(9,20)-F(M4,24)*(z+1)*z*z/elo(F(31,16)*z)
    near-=F(M,2)*z**4/elo(F(47,16)*z)+F(M*M4,24)*z**6/elo(F(79,16)*z)
    assert away>0 and near>0
    a,_=atan_b(F(1,5));_,b=atan_b(F(1,239));p=16*a-4*b
    assert elo(p*p/27)>F(10,7)
    assert F(14,13)**9*F(71,100)**20<F(1,2)
    assert (2*F(1733,1000)+F(1,4))**2<14
    print('dual away / near positive certificate margins',float(away),float(near))


if __name__=='__main__':
    large_t();small_t()
