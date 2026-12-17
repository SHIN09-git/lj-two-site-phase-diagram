from fractions import Fraction as F
import math
from collections import defaultdict
# G_x=2pi*m, G_y=(2pi/sqrt(3))*(2n-m), hence normalized squared length
# Q=m^2-m*n+n^2 and cos^2(3theta)=(G_x^3-3 G_x G_y^2)^2 / |G|^6.
shells=defaultdict(set)
for m in range(-6,7):
    for n in range(-6,7):
        Q=m*m-m*n+n*n
        if Q==0:continue
        x=m;y2=F((2*n-m)**2,3)
        c=F((x*x*x-3*x*y2)**2,(x*x+y2)**3)
        shells[Q].add(c)
assert sorted(shells)[:2]==[1,3] and shells[1]=={0} and shells[3]=={1}
A=F(1); B=F(9); D=F(2); H=F(1); K=F(1,10)
# 6K+Ay-By/(H+Dy): quadratic numerator.
co=[A*D,6*K*D+A*H-B,6*K*H]
u,v,w=map(float,co)
lo=(-v-math.sqrt(v*v-4*u*w))/(2*u)
hi=(-v+math.sqrt(v*v-4*u*w))/(2*u)
assert 0<lo<hi
f=lambda x,c:float(6*K)+float(A)*x*x-float(B*c)*x*x/float(H+D*x*x)
assert f(math.sqrt((lo+hi)/2),1)<0 and f(math.sqrt(hi)*1.01,1)>0
assert f(math.sqrt(hi),0)>0
limit=4*math.pi/math.sqrt(hi)
for h in [.025,.014,.006]:
    aim=math.sqrt(hi)*.98
    N=3*round((4*math.pi/(aim*h*h))/3)
    assert f(4*math.pi/(N*h*h),1)<0 and N*h*h>limit
print('Exact first two reciprocal shells, positive roots, and three commensurate cells pass')
