"""Rational fourth-/third-order energy tests, with full square and hexagon tails."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'square-phonon-counterexample'),str(ROOT/'phonon-stability')]
from square_bounds import square, IV, tail
from bounds import sums


def polynomials(R):
    agg=defaultdict(lambda:[0]*6)
    for m in range(-R,R+1):
        for n in range(-R,R+1):
            Q=m*m+n*n
            if not Q:continue
            z=agg[Q]
            if n%2:
                z[0]+=1;z[1]+=m*m;z[2]+=m**4
            if n%2 and m%2:
                z[3]+=1;z[4]+=m*m*n*n
            z[5]+=(m+n)**4
    H=defaultdict(int)
    for m in range(-R,R+1):
        for n in range(-R,R+1):
            Q=m*m+n*n
            if Q:H[Q]+=(m+n)**6
    out=[]
    for s in (6,3):
        x=s*(s+1);y=x*(s+2);z=y*(s+3)
        direct_A=sum(F(12*x*p*Q*Q-48*y*q*Q+16*z*r,3*Q**(s+4))
                     for Q,(p,q,r,_,_,_) in agg.items())
        direct_B=sum(F(2*((4*x-8*y)*p*Q*Q+16*z*q),Q**(s+4))
                     for Q,(_,_,_,p,q,_) in agg.items())
        third=sum(F(3*x*agg[Q][5]*Q-y*t,Q**(s+3))
                  for Q,t in H.items())
        tA=F(12*x+48*y+16*z,3)*tail(R,s+2)
        tB=2*(4*x+8*y+4*z)*tail(R,s+2)
        tC=(12*x+8*y)*tail(R,s)
        out.append([IV(d-e,d+e) for d,e in [(direct_A,tA),(direct_B,tB),(third,tC)]])
    return out


def main():
    (Al,At,Ac,Ax),(Bl,Bt,Bc,Bx)=square(56)
    tx,tu=Ax/Bx,(Al+At+Ac)/(Bl+Bt+Bc)
    X,Y=polynomials(56)
    coeff=[x-2*tx*y for x,y in zip(X[:2],Y[:2])]
    A,B=coeff
    C=X[2]-2*tu*Y[2]
    assert 52<A.a<A.b<54 and -455<B.a<B.b<-452
    assert (2*A+B).b < -340 and (2*A-B).a > 550
    assert C.b<-320
    z=sums(48,(3,6))
    Z3,Z6=IV(*z[3][:2]),IV(*z[6][:2])
    M3,M6=IV(*z[3][2:]),IV(*z[6][2:])
    tc=F(19,10)*Z6/Z3
    H=-84*M6+30*tc*M3
    tri=-F(1431,5)*Z6
    cap=tri.b+max(abs(H.a),abs(H.b))
    assert cap < -1500
    for name,v in [('stripe quartic A0',A),('mixed quartic B0',B),('diagonal 2A0+B0',2*A+B),
                   ('square critical cubic sum',C),('triangular isotropic cubic sum',tri),
                   ('triangular sixth angular cubic sum',H),('uniform triangular upper cubic sum',IV(cap))]:
        print(name,'x 10^7 outward',v.show(7))


if __name__=='__main__':
    main()
