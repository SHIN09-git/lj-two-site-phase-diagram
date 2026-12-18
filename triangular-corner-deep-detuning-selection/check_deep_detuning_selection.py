from itertools import product, combinations
from fractions import Fraction as F
verts=[q for q in product((-1,1),repeat=3) if abs(sum(q))==1]
assert len(verts)==6
count={}
for q,p in combinations(verts,2):
    d=sum(x!=y for x,y in zip(q,p))
    pair=(d,sum(q)*sum(p))
    count[pair]=count.get(pair,0)+1
assert count=={(1,-1):6,(2,1):6,(3,-1):3}
M=3
assert set((i,j) for i,j in product(range(-M,M+1),repeat=2) if i*i+i*j+j*j==1)=={(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)}
count=0
for i in range(-39,80):
    r=F(i,80)
    for k in range(1,81):
        n=F(k,40)
        assert -r*(r+2)*n*n-2*(1-r)*n<0
        count+=1
print("15 unordered colour pairs, six oriented shortest lattice periods and",count,"exact strict calibration gaps")
