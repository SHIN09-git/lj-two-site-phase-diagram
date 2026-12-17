"""Independent Ewald diagnostic of the long-wave normal softening exponents."""
from math import exp,log,pi,sqrt
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import gammaincc,gamma

mp.mp.dps=38
rho=2/sqrt(3)
T=.75


def zeta_A(u):
    v=mp.mpf(u)
    return float(6*mp.zeta(v)*mp.power(3,-v)*(mp.zeta(v,mp.mpf(1)/3)-mp.zeta(v,mp.mpf(2)/3)))


def exp_rem(z):
    if z<.003:
        return z*z*(-.5+z*(1/6+z*(-1/24+z*(1/120-z/720))))
    return -np.expm1(-z)-z


def cos_rem(z):
    w=z*z
    if abs(z)<.05:return w*w*(-1/24+w*(1/720-w/40320))
    return 2*np.sin(z/2)**2-w/2


def ewald(u,k):
    R=11
    m,n=np.meshgrid(np.arange(-R,R+1),np.arange(-R,R+1))
    Q=m*m-m*n+n*n
    ok=(Q>0)&(np.maximum.reduce((abs(m),abs(n),abs(m-n)))<=R)
    Q=Q[ok].astype(float)
    P=k*(m[ok]-.5*n[ok])
    out=sum(np.array([cos_rem(p) for p in P])*Q**-u*gammaincc(u,T*Q))
    x0=k*k/(4*T)
    y0=log(x0)
    # The reciprocal origin is integrated by x=k^2/(4t), preserving
    # the singular long-range term rather than estimating it from a cutoff.
    a=quad(lambda y:exp((1-u)*y)*exp_rem(exp(y)),y0,0,
           epsabs=1e-14,epsrel=3e-10)[0]
    b=1/(u-1)-1/(u-2)-quad(lambda x:exp(-x)*x**(-u),1,np.inf,epsabs=1e-14)[0]
    out+=pi*rho*(k*k/4)**(u-1)*(a+b)/gamma(u)
    # Reciprocal nonzero terms, paired and with their quadratic pieces removed.
    J=np.array([(i,j) for i in range(5) for j in range(-4,5) if i or j>0])
    gx=2*pi*J[:,0];gy=(2*pi/sqrt(3))*(J[:,0]+2*J[:,1])
    g2=gx*gx+gy*gy
    def pair(t):
        W=g2/(4*t);I=W<95
        if not I.any():return 0.
        x=k*k/(4*t);y=k*gx[I]/(2*t)
        cm=2*np.sinh(y/2)**2
        rr=np.where(abs(y)<.08,y**4*(1/24+y*y*(1/720+y*y/40320)),cm-y*y/2)
        z=exp_rem(x)-rr-np.expm1(-x)*cm
        return 2*pi*rho*t**(u-2)*np.dot(np.exp(-W[I]),z)/gamma(u)
    out+=quad(pair,0,T,epsabs=1e-19,epsrel=3e-8)[0]
    return out


def main():
    for p,q in [(7,2.35),(8,2.7),(7.2,3.4),(12,4),(7.85,4.6),(12,6)]:
        r,s=(p+2)/2,(q+2)/2
        zero=zeta_A(r-1)/zeta_A(s-1)
        if q<4:
            target=zero*pi*rho*4**(1-s)*gamma(3-s)/(gamma(s)*(s-1)*(s-2))
            form=lambda k: k**q
        elif q==4:
            target=zero*pi*rho/32
            form=lambda k: k**4*log(1/k)
        else:
            target=(zero*zeta_A(s-2)-zeta_A(r-2))/64
            form=lambda k:k**4
        rates=[]
        for k in [.02,.006,.0018,.00055]:
            x=zero*ewald(s,k)-ewald(r,k)
            assert x<0 and target>0
            rates.append((-x/form(k))/target)
        assert .6<rates[-1]<1.5
        print('p,q',p,q,'zero',zero,'predicted coefficient',target,
              'ratio Ewald / leading',*[round(x,8) for x in rates])


if __name__=='__main__':
    main()
