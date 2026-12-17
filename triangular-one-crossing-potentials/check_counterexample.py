from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
R=128; scale=2**44
N=Counter()
for m in range(-R,R+1):
    for n in range(-R,R+1):
        if 0<max(abs(m),abs(n),abs(m-n))<=R:
            N[m*m-m*n+n*n]+=1
assert sum(N.values())==3*R*(R+1)
@lru_cache(None)
def zbound(s,only_not3=False):
    a,b=s.numerator,s.denominator
    lo=hi=0
    S=scale**b
    for Q,c in N.items():
        if only_not3 and Q%3==0:continue
        qr=Q**a; l=0;h=scale+1
        while h-l>1:
            mid=(l+h)//2
            if mid**b*qr<=S:l=mid
            else:h=mid
        lo+=c*l;hi+=c*h
    # 6 (4/3)^s R^(2-2s)/(2s-2) <= 6 (4/3)^ceil(s) R^-2(s-1)/(2s-2).
    # R=2^7: floor the exponent only to make its dyadic bound outward.
    k=14*(s-1); n=(s.numerator+s.denominator-1)//s.denominator
    t=6*F(4,3)**n*F(1,2)**(k.numerator//k.denominator)/(2*s-2)
    return F(lo,scale),F(hi,scale)+t
coef=[(F(9,4),-F(1,1000)),(F(5,2),F(1)),(F(4),-F(5,4)),(F(6),F(1,100))]
rows=[]
for label,power,mul,sgn in [
        ('corner',lambda p:p/2+1,lambda p:1,-1),
        ('longitudinal',lambda p:p/2,lambda p:3*p+2,1),
        ('compressive transverse',lambda p:p/2,lambda p:1,1)]:
    lo=hi=0
    for p,b in coef:
        cc=b*mul(p)*sgn; a,e=zbound(power(p),label=='corner')
        lo+=min(cc*a,cc*e);hi+=max(cc*a,cc*e)
    rows.append(lo)
    print(label,float(lo),float(hi))
assert all(a>b for a,b in zip(rows,[1,20,6]))
print('Three disjoint strict rational margin certificates pass')
