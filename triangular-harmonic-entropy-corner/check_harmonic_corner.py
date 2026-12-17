from fractions import Fraction as F
import mpmath as m
m.mp.dps=63

for i in range(-30,31):
    for j in range(-30,31):
        assert ((i*i+i*j+j*j)%3==0)==((2*i+j)%3==0)
K=(F(2,3),F(1,3))
def rs(x,y):return x*x-x*y+y*y
for i in range(-20,21):
    for j in range(-20,21):
        i1,j1=2-i,1-j
        assert rs(i-K[0],j-K[1])==rs(i1-2*K[0],j1-2*K[1])
def Z(u):return 6*m.zeta(u)*m.dirichlet(u,[0,1,-1])
def E(u):return (1-3**(-u))*Z(u)
def H(x):return (3*x+2)*Z(x/2)/E((x+2)/2)
def bounds(p,q):
    tz=E((p+2)/2)/E((q+2)/2)
    tl=(3*p+2)*Z(p/2)/((3*q+2)*Z(q/2))
    c=((1-3**(1-p/2))*Z(p/2)-tz*(1-3**(1-q/2))*Z(q/2))/8
    return tz,tl,c
for q in map(m.mpf,['2.7','3.0','3.6']):
    a,b=m.mpf('3.776'),m.mpf(60)
    assert H(a)<H(q)<H(b)
    for it in range(90):
        p=(a+b)/2
        if H(p)>H(q):b=p
        else:a=p
    p=(a+b)/2
    tz,tl,c=bounds(p,q);assert abs(tz-tl)<m.mpf('1e-23') and c>0
    w1=tz*m.diff(H,p)/H(q)
    tz1,tl1,c1=bounds(p+m.mpf('1e-9'),q)
    assert w1>0 and abs((tl1-tz1)/(m.mpf('1e-9')*w1)-1)<m.mpf('1e-7')
# Radial susceptibility coefficients with two normalized equal corners.
for j in [1,2,3,4]:
    e=m.mpf('1e-42'); A=m.mpf('1.47')
    exact=2*m.pi*A*(m.log(1+1/(e*A)) if j==1 else (e**(1-j)-(e+1/A)**(1-j))/(j-1))
    asym=2*m.pi*A*(m.log(1/e) if j==1 else e**(1-j)/(j-1))
    assert abs(exact/asym-1)<m.mpf('.01')
print('3721 color congruences, 1681 congruent shifted vectors, three window-opening slopes, and four corner derivatives pass')
