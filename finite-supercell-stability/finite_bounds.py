"""Exact intervals for the finite-supercell asymptotic coefficients."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'phonon-stability'),str(ROOT/'normal-stability')]
from bounds import sums, fmt, sector_sums
from normal_bounds import cross_moments


def atan_inv(m,n):
    z=sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
    e=F((-1)**n,(2*n+1)*m**(2*n+1))
    return min(z,z+e),max(z,z+e)


def pi_bounds():
    a,b=atan_inv(5,16)
    c,d=atan_inv(239,8)
    return 16*a-4*d,16*b-4*c


def J_bounds(R):
    T=defaultdict(int)
    for m in range(-R,R+1):
        for n in range(max(-R,m-R),min(R,m+R)+1):
            sign=(0,1,-1)[(m+n)%3]
            T[m*m-m*n+n*n]+=(2*m-n)**3*sign
    out={}
    for s in (4,7):
        direct=sum(F(j,8*Q**s) for Q,j in T.items() if Q)
        tail=6*F(4,3)**(s-1)*F(1,(2*s-5)*R**(2*s-5))
        out[s]=direct-tail,direct+tail
    return out


def main():
    s=sums(64,(2,3,5,6))
    aa,a=s[6][0]/s[3][1]*F(19,10),s[6][1]/s[3][0]*F(19,10)
    aaA=(F(17,8)*aa*s[2][0]-4*s[5][1])/24
    aA=(F(17,8)*a*s[2][1]-4*s[5][0])/24
    bB=(aa*s[2][2]/4-F(7,16)*s[5][3])/24
    B=(a*s[2][3]/4-F(7,16)*s[5][2])/24
    assert bB<B<0<aaA+2*bB
    p,P=pi_bounds()
    high=[16*p*p/3*(aaA-B)/(F(5,4)*s[3][1]),
          16*P*P/3*(aA-bB)/(F(5,4)*s[3][0])]
    E=cross_moments(64,(4,7))
    zl,zh=E[7][0]/E[4][1],E[7][1]/E[4][0]
    c=F(1,2)-F(3,2*3**3)
    d=F(1,2)-F(3,2*3**6)
    K=[(d*s[6][0]-c*zh*s[3][1])/4,(d*s[6][1]-c*zl*s[3][0])/4]
    l,h=J_bounds(64)[4]
    v,w=J_bounds(64)[7]
    jlo,jhi=min(zl*l,zh*l)-w,max(zl*h,zh*h)-v
    assert jlo<jhi<0
    r=F(1732050807568877,10**15)
    rr=F(1732050807568878,10**15)
    assert r*r<3<rr*rr
    cube3=(-r*jhi/12,-rr*jlo/12)
    low=[(4*p/3)**2 * K[0]/(F(3,2)*E[4][1]),
         (4*P/3)**2 * K[1]/(F(3,2)*E[4][0])]
    low3=[(4*p/3)**3 * cube3[0]/(F(3,2)*E[4][1]),
          (4*P/3)**3 * cube3[1]/(F(3,2)*E[4][0])]
    for name,intv in [("upper coefficient",high),("lower coefficient",low),
                      ("cubic K coefficient",cube3),("lower cubic coefficient",low3)]:
        print(name,'x 10^7 outward',fmt(*intv,7))
    assert F(14,10)<high[0]<high[1]<F(15,10)
    assert F(8,100)<low[0]<low[1]<F(9,100)
    assert F(49,1000)<low3[0]<low3[1]<F(51,1000)
    for rem in (1,2):
        ds=[]
        for i in range(-3,4):
            for j in range(-3,4):
                x,y=F(i)-F(rem,3),F(j)-F(rem,3)
                ds.append((x*x+x*y+y*y,x,y))
        ds.sort()
        assert all(item[0]==F(1,3) for item in ds[:3]) and ds[3][0]==F(4,3)
        print('N mod 3',rem,'nearest integer shifts',[(str(r),str(s))for _,r,s in ds[:3]])


if __name__=="__main__":
    main()
