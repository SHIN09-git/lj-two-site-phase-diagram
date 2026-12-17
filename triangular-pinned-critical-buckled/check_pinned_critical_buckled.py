from fractions import Fraction as F
from math import comb
import mpmath as m
import sympy as S
x,p,q,j,Jp,Jq,N=S.symbols('x p q j Jp Jq N')
P=p+2;Q=q+2;D=P-x*Q; Y=P**2-x*Q**2
B=j/48; Ae=D/24; Be=-((p+4)*Jp-x*(q+4)*Jq)/96; C=-N/288
Aee=-(3*Y+2*D)/96
k=Aee-2*Ae*Be/B+11*Ae**2*C/(6*B**2)
assert S.cancel(k-(Aee+D*((p+4)*Jp-x*(q+4)*Jq)/(24*j)-11*D**2*N/(432*j**2)))==0
for n,check in [(2,F(1,2)),(4,F(3,8))]:assert F(comb(n,n//2),2**n)==check
assert 6+F(6,4**3)+6*F(4,3)**3*(F(1,3**5)+F(1,4*3**4))<7
assert -F(7,288)+F(6,5)*F(3,176)/F(6,7)==-F(7,15840)
m.mp.dps=35
Z=lambda u:6*m.zeta(u)*m.dirichlet(u,[0,1,-1])
E=lambda u:(1-3**(-u))*Z(u)
H=lambda u:(3*u+2)*Z(u/2)/E((u+2)/2)
J=lambda u:(u+2)*E((u+4)/2)/E((u+2)/2)
for p,q in [('30','2.05'),('3','2.5'),('4','3.5'),('4.2','4')]:
    p,q=map(m.mpf,[p,q]);hp,hq=H(p),H(q);jp,jq=J(p),J(q)
    lo=m.mpf(0);hi=min(1,hp/hq)
    f=lambda x:4*(p+2-x*(q+2))**2-3*(hp-hq*x)*(jp-jq*x)
    assert f(lo)<0<f(hi)
    for _ in range(95):
        x=(hi+lo)/2
        if f(x)>0:hi=x
        else:lo=x
    D=p+2-x*(q+2);Y=(p+2)**2-x*(q+2)**2
    j=jp-x*jq; beta=(p+4)*jp-x*(q+4)*jq;N=jp*J(p+2)-x*jq*J(q+2)
    K=-(3*Y+2*D)/96+D*beta/(24*j)-11*D**2*N/(432*j*j)
    assert K<-(Y+2*D)*m.mpf(7)/15840
print('All-domain rational bound and four independently located critical Mie roots pass')
