"""Exact power series at w=sqrt(r)=0 over Q(p), p=sqrt(pi)."""
from sympy import QQ
from sympy.polys.ring_series import (rs_sin,rs_cos,rs_asin,rs_nth_root,rs_trunc,
                                    rs_series_inversion,rs_diff)
from sympy.polys.rings import ring


def expand(n):
    field=QQ.frac_field('p')
    ring0,w=ring('w',field)
    p=ring0(field.gens[0])
    pi=p**2
    r=w**2
    def solve(z,x,y,k):
        def trunc(f):
            return rs_trunc(f,w,k)

        def sin(f):
            return rs_sin(trunc(f),w,k)

        def cos(f):
            return rs_cos(trunc(f),w,k)

        def inv(f):
            return rs_series_inversion(trunc(f),w,k)

        def sqrt(f):
            return rs_nth_root(trunc(f),2,w,k)

        u=r*z
        l=pi-w*x
        T=w*y
        nu=sqrt(1-u*u)
        invc=inv(sqrt(1-3*r*r/4))/2
        q=l*r*invc
        # Rotation of (3-u, C*nu) on the face.
        a=trunc((3-u)*cos(q)+inv(invc)*nu*sin(q))
        B=trunc((3-u)*invc*sin(q)-nu*cos(q))
        A=trunc(3+r*B*T/2)
        d=trunc((1+u)*cos(w*x)+r*nu*sin(w*x))
        dp=trunc((1+u)*sin(w*x)-r*nu*cos(w*x))
        f=A-a
        g=trunc(dp-(2*A*sin(T)+r*B*(1+2*cos(T)))/3)
        h=trunc(d-(A*(2*cos(T)-1)-2*r*B*sin(T))/3)
        chi=trunc(pi/2-rs_asin(u,w,k)+r*(4*l+2*T)-3*(1-r*r)*(B+nu))
        slope=trunc((3+u*u-(3-u)**2*invc**2)*l+(2-B*B/2)*T+3*r*(B+nu))
        return f,g,h,chi,slope,B

    z,x,y=pi,2*p,p
    for i in range(1,n+1):
        f,g,h,*_=solve(z,x,y,i+3)
        dz=-f.coeff(w**(i+2))
        dg=g.coeff(w**(i+1))
        dh=h.coeff(w**(i+2))
        dy=(dh+dz+2*p*dg)/(2*p)
        z+=w**i*dz
        y+=w**i*dy
        x+=w**i*(2*dy-dg)
    f,g,h,chi,slope,B=solve(z,x,y,n+3)
    assert f==0 and rs_trunc(g,w,n+2)==0 and h==0
    assert rs_diff(chi,w)==rs_trunc(2*w*slope,w,n+2)
    if n>=8:
        expected=[p**2/2,0,3*p**2/4,0,3*p**4/4,-3*p**3/2,(p**6+12*p**2)/16,
                  9*p**5/32,(-19*p**8-52*p**4)/64,(7491*p**7+1920*p**3)/5120,
                  (-6*p**10-4633*p**6)/1920]
        assert rs_trunc(chi,w,11)==sum(a*w**j for j,a in enumerate(expected))
    for i in range(n+1):
        print(i,*(str(q.coeff(w**i)) for q in (z,x,y,chi,B)))
    return chi

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError('Run without -O.')
    print('i Z X Y chi B')
    print('chi =',expand(8))
