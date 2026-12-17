from fractions import Fraction as F
from collections import Counter
R=10
Q0=Counter(i*i-i*j+j*j for i in range(-R,R+1) for j in range(-R,R+1)
           if 0<max(abs(i),abs(j),abs(i-j))<=R)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def ex(c,a):return mul((c,c),a)
def div(a,b):
    assert b[0]>0
    return mul(a,(1/b[1],1/b[0]))
log=sum((F(2,(2*i+1)*3**(2*i+1)) for i in range(24)),F(0))
L2=log,log+F(2*9,8*49*3**49)
def moments(n,j,odd=False):
    lo=sum((c*F(q**j,2**(n*q)) for q,c in Q0.items() if not odd or q%3),F(0))
    def term(k):return F(6*k**(2*j+1),2**((3*n*k*k+3)//4))
    K=R+1
    rho=F((K+1)**(2*j+1),K**(2*j+1))*F(1,2**(3*n*(2*K+1)//4-1))
    assert rho<1
    return lo,lo+term(K)/(1-rho)
def eta_ell(n):
    t=ex(n,L2);E=moments(n,0,True)
    L=add(ex(F(3,8),mul(t,moments(n,2))),ex(F(-1,4),moments(n,1)))
    return t,div(mul(t,moments(n,1,True)),E),div(L,E),E
t,el,ll,E=eta_ell(1)
pin=ex(F(3,100),mul(t,E))
assert F('.0721')<pin[0]<pin[1]<F('.0723')
for n,low,high in [(6,F('2.0002'),F('2.0005')),(8,F('.9315'),F('.9319'))]:
    h,eh,lh,Eh=eta_ell(n); z=F(101,100)
    dt=add(ex(z,h),neg(t)); D=add(ex(z,eh),neg(el)); B=add(ex(z,lh),neg(ll))
    assert dt[0]>0 and D[0]>0 and B[0]>0
    lam=div(mul(D,D),ex(6,mul(dt,B)))
    assert low<lam[0]<lam[1]<high
    A=div(ex(z,mul(t,E)),mul(h,Eh))
    assert mul(A,h)[0]>t[1]
    print(n,'lambda',float(lam[0]),float(lam[1]))
print('Same strictly positive pinning, opposite nonlinear thresholds (all rational checks)')
