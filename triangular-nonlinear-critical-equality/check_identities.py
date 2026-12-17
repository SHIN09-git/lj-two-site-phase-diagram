"""Finite exact checks of the discrete critical square and integration by parts."""
from fractions import Fraction as F
from random import Random
rng=Random(1817)
for n in range(3,16):
    field=lambda:[F(rng.randrange(-20,21),53) for _ in range(n*n)]
    D=lambda a,t:[(a[((i+(t==0))%n)*n+(j+(t==1))%n]-
                   a[((i-(t==0))%n)*n+(j-(t==1))%n])/2
                  for i in range(n) for j in range(n)]
    u,v,z0,z1,z2=[field() for i in range(5)]
    d=[x+y for x,y in zip(D(u,0),D(v,1))]
    R=[(a-b)**2+(b-c)**2+(c-a)**2 for a,b,c in zip(z0,z1,z2)]
    k=F(11,19); alpha=F(7,3);B=k*k*alpha;A=2*k*alpha
    S=[x+k*y for x,y in zip(d,R)]
    r2=[y*y for y in R]
    assert all(y>=0 for y in R)
    assert sum(alpha*x*x/2+A*x*y/2+B*y*y/2 for x,y in zip(d,R))==alpha*sum(x*x for x in S)/2
    assert k*sum(y**3 for y in R)==sum(a*b for a,b in zip(S,r2))+sum(a*b for a,b in zip(u,D(r2,0)))+sum(a*b for a,b in zip(v,D(r2,1)))
print("13 periodic cells: discrete critical square and IBP exact")
