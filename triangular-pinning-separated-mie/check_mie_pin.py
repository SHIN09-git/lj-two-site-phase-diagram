import mpmath as m
import numpy as np
m.mp.dps=42
p=m.mpf(3);q=m.mpf('2.5');r=(1+p/2);s=1+q/2
Z=lambda u:6*m.zeta(u)*m.dirichlet(u,[0,1,-1])
ER=(1-3**(-r))*Z(r);ES=(1-3**(-s))*Z(s)
tauz=ER/ES; taul=(3*p+2)*Z(r-1)/((3*q+2)*Z(s-1))
az=tauz**(1/(p-q)); al=taul**(1/(p-q))
assert al<az
req=lambda a:1.5*p*a**(-p-2)*(ER-a**(p-q)*ES)
assert req(al/2)>req(al)>req((al+az)/2)>0
m1,m2=np.meshgrid(np.arange(-180,181),np.arange(-180,181))
Q=(m1*m1-m1*m2+m2*m2).astype(float);Q[Q==0]=np.inf
wK=1-np.cos((m1+m2)*2*np.pi/3)
for a in [al/2,al,(al+az)/2]:
    tau=float(a**(p-q)); a=float(a)
    w0=float(p)*a**float(-p-2)
    coef=w0*(tau*Q**float(-s)-Q**float(-r))
    assert abs(np.sum(coef*wK)+float(req(m.mpf(a))))<2e-4*max(1,w0)
    for x,y in [(.7,.9),(np.pi,0),(1.9,2),(1,1.1)]:
        D=np.sum(coef*(1-np.cos(m1*x+m2*y)))
        assert D+float(req(m.mpf(a)))>0
print('Three Mie endpoint samples and twelve noncorner force-constant comparisons pass')
