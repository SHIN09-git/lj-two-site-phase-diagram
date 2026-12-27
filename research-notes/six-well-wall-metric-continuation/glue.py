"""Cubic separation from the analytically continued edge cost."""
from flint import arb as R, ctx
from certify import SIGMA, cost, refine, shoot

ctx.prec=280


def coefficients():
    left=R(".13292676456115458284")
    right=R(".13292676456115458285")
    for _ in range(135):
        m=((left+right)/2).mid()
        z=2*shoot(m)["x"]-1
        if z>0:
            right=m
        elif z<0:
            left=m
        else:
            break
    assert shoot(left)["x"]<R(".5")<shoot(right)["x"]
    theta=left.union(right)
    assert theta.rad()<R("1e-50")
    r=(2*(1-theta)/3).sqrt()
    k=(3*(1+theta)/(1-theta)).sqrt()
    phi=((k*k+3).sqrt()/2).atan()
    a=phi/k
    dk=3/(k*(1-theta)**2)
    fp=-2/a.sin()**2+(k*k+3)/phi.sin()**2-2/phi.cos()**2
    fk=2/a.tan()+2*a/a.sin()**2-2*k/phi.tan()
    dphi=-fk*dk/fp
    du=dphi/(phi.sin()*phi.cos())-k*dk/(k*k+3)
    dT=2*du/(r*(1+2*theta))
    c=r*theta*(1+2*theta)*dT**3/4
    assert R('9.65804516')<dT<R('9.65804518')
    assert R('28.8128260')<c<R('28.8128261')
    print('theta_e, u0 slope, T slope, cubic coefficient')
    print(*(x.str(22) for x in (theta,du,dT,c)))
    return theta,phi,r,dT,c


def check():
    te,phi,r,dT,c=coefficients()
    # The a priori root enclosure is supplied by the last threshold comparison
    # in compact.py, not by convergence of a floating point search.
    from gate import regular
    from compact import cover, hull, box
    a,b=R('.76029'),R('.7603')
    interval=box(a,b)
    first=R(0).union(2*SIGMA)
    # Capture all possible roots for the subinterval.
    hits=cover(interval,[(first,first)],float(interval.rad())*4,[0,0])
    x,y=hull(hits)
    assert regular(interval,x,y)[5]<0
    from compact import refine as narrow
    for _ in range(3):
        x,y=narrow(interval,x,y)
    assert x.rad()+y.rad()<R('.0003')
    for k in [5,7,9,11]:
        e=R(10)**(-k)
        t=te+e
        rate=(2*(1-t)/3).sqrt()
        assert a<rate<b
        psi,l,T=refine(t,x,y)
        chi,H,B=cost(t,psi,l,T)
        nu,u=psi.sin_cos()
        assert (chi-psi-rate*(4*l+2*T)+3*(1-rate**2)*(B+nu)).contains(0)
        diff=(chi+SIGMA-2*shoot(t)['tau'])/e**3
        print(k,(T/e).str(14),((1-H)/T**2).str(12),diff.str(14))
        assert abs(diff-c)<500*e
        assert abs(T/e-dT)<130*e
        assert abs((1-H)/T**2-R(1)/8)<e
        assert abs((1-B)/T-3*r/2)<10*e


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check()
