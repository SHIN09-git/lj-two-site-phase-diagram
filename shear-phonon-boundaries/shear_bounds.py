"""Exact shear slopes, K drift, and K-threshold curvature."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phonon-stability'),str(ROOT/'normal-stability')]
from bounds import sums, fmt, sector_sums
from normal_bounds import cross_moments


def tripole(R):
    T=defaultdict(int)
    for m in range(-R,R+1):
        for n in range(max(-R,m-R),min(R,m+R)+1):
            Q=m*m-m*n+n*n
            if not Q:
                continue
            w=2*m-n
            T[Q]+=(w**3-9*w*n*n)*(0,1,-1)[(m+n)%3]
    out={}
    for s in (5,8):
        val=sum(F(t,8*Q**s)for Q,t in T.items())
        tail=6*F(4,3)**(s-1)*F(1,(2*s-5)*R**(2*s-5))
        out[s]=val-tail,val+tail
    return out


def main():
    R=64
    z=sums(R,(3,6))
    tau_c=(z[6][0]/z[3][1]*F(19,10),z[6][1]/z[3][0]*F(19,10))
    L=(F(192,25)*z[6][0]/z[3][1],F(192,25)*z[6][1]/z[3][0])
    M=((7*z[6][2]-F(5,2)*tau_c[1]*z[3][3])/(F(5,4)*z[3][1]),
       (7*z[6][3]-F(5,2)*tau_c[0]*z[3][2])/(F(5,4)*z[3][0]))
    assert M[0]/L[1]>F(1,4) and M[1]/L[0]<F(3,10)
    for name,band in [('compression L',L),('anis M',M),('tension axis slope',(L[0]+M[0],L[1]+M[1])),
                      ('reflection slope',(M[0]+L[0]**2/(8*M[1]),M[1]+L[1]**2/(8*M[0])))]:
        print(name,'x10^8',fmt(*band,8))

    E=cross_moments(R,(4,7))
    tz=E[7][0]/E[4][1],E[7][1]/E[4][0]
    J=tripole(R)
    c=F(1,2)-F(3,2*3**3)
    d=F(1,2)-F(3,2*3**6)
    K=[(d*z[6][0]-c*tz[1]*z[3][1])/4,(d*z[6][1]-c*tz[0]*z[3][0])/4]
    S=[F(1732050807568877,10**15),F(1732050807568878,10**15)]
    assert S[0]**2<3<S[1]**2
    assert min(J[5]+J[8])>0 and K[0]>0
    G=[S[0]/4*(14*J[8][0]-8*tz[1]*J[5][1]),S[1]/4*(14*J[8][1]-8*tz[0]*J[5][0])]
    assert G[0]>0
    shift=G[0]/(2*K[1]),G[1]/(2*K[0])
    rise=(30*tz[0]+G[0]**2/(6*E[4][1]*K[1]),30*tz[1]+G[1]**2/(6*E[4][0]*K[0]))
    for name,band in [('K slope in wave vector',shift),('normal threshold coefficient',rise)]:
        print(name,'x10^8',fmt(*band,8))
    return L,M,shift,rise


if __name__=="__main__":
    main()
