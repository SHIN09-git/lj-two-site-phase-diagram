from fractions import Fraction as F
import sympy as S
import mpmath as m
y,A,B,D,H=S.symbols('y A B D H', positive=True)
phi=A*y-B*y/(H+D*y)
ystar=(S.sqrt(B*H/A)-H)/D
assert S.simplify(S.diff(phi,y).subs(y,ystar))==0
assert S.simplify(phi.subs(y,ystar)+(S.sqrt(B)-S.sqrt(A*H))**2/D)==0
m.mp.dps=55
for a,b,d,h,c in [(2,3,4,5,0),(1,9,2,1,0),(3,40,2,3,2)]:
    f=lambda x:a*x*x+c*x-b*x*x/(h+d*x*x)
    closed=max(m.mpf(0),m.sqrt(b)-m.sqrt(a*h))**2/(6*d)
    v=-min(f(m.mpf(i)/1000) for i in range(3500))/6
    assert 0<=v+F(1,1000000)<=closed+F(1,1000000)
    if not c:assert abs(v-closed)<m.mpf('1e-6')
for q in [F(21,10),F(5,2),F(29,10)]:
    assert 6-2*q>0
# Positive derivative G with negative fixed-path K: compression is the stable side.
K0=F(-1,8);G=F(2,3);Kreq=F(1,27);sig=(K0-Kreq)/G
assert sig<0 and K0-G*(sig-F(1,100))>Kreq>K0-G*(sig+F(1,100))
print('Sharp angular envelope, cubic variant, and compression-side threshold checks pass')
