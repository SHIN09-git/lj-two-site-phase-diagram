from fractions import Fraction as F
from math import log, sqrt
from random import Random
r=Random(37)
checks=0
for n in range(3,17):
    row=[F(r.randrange(-6,7),7) for _ in range(n)]
    a=[F(r.randrange(-8,9),11) for _ in range(n)]
    B=[[row[(i-j)%n] for j in range(n)] for i in range(n)]
    tr=sum(B[i][j]**2 for i in range(n) for j in range(n))
    assert all(sum(b*b for b in line)==tr/n for line in B)
    assert sum(B[i][j]**2*abs(a[i]*a[j]) for i in range(n) for j in range(n))<=tr/n*sum(x*x for x in a)
    checks+=1
for N in [64,256,1024,4096,16384]:
    L=log(N+2); T=sqrt(L)
    eps=1/(N*N*L*L)
    assert eps*N*N*L<1 and eps*N*N/T<1
    assert eps*N*N*sqrt(T)*L<1 and eps*N*N*T<1
    # Diagonal gradient term with Q*=N^-2.
    assert abs(N*N*(eps*N*N/T)*(N**-2)-1/(T*L*L))<1e-14
    tr=sum(8*j*(N/j)**4 for j in range(max(1,int(sqrt(T))),N//2+1))
    assert tr < 40*N**4/T
print(checks,"exact circulant trace bounds, 5 spectral-square and 5 finite-temperature scales")
