from fractions import Fraction as F
from math import comb
def avg_cos(n):
    return F(comb(n,n//2),2**n) if n%2==0 else F(0)
R=6*avg_cos(2); R2=36*avg_cos(4); var=R2-R*R
assert (R,R2,var)==(3,F(27,2),F(9,2))
for A,B in [(F(3,2),F(2,5)),(F(1,10),F(11,7))]:
    M=4*B/A
    assert B*R2/2-A*M*var/2<0
b=F(3,7); alpha=F(13,4); B=b*b*alpha; A=2*alpha*b
for R in [F(0),F(2,5),F(9,7)]:
    for w in [F(-4,7),F(1,3),-b*R]:
        assert alpha*w*w/2+A*R*w/2+B*R*R/2==alpha*(w+b*R)**2/2
u=[F(1,5),F(-1,4),F(2,3),F(1,7),F(-5,6)]
R=[F(2,7),F(1,9),F(3,10),F(0),F(2,3)]; N=len(u)
D=lambda v:[(v[(i+1)%N]-v[(i-1)%N])/2 for i in range(N)]
RR=[x*x for x in R]; Sv=[w+b*r for w,r in zip(D(u),R)]
assert b*sum(x**3 for x in R)==sum(x*y for x,y in zip(RR,Sv))+sum(x*y for x,y in zip(u,D(RR)))
print('Mean-zero dual-soft profile and exact pinned optical-critical square identities pass')
