"""Two-angle equations near an interior solution. First derivatives by interval arithmetic."""
from flint import arb as R

class Wide(Exception):
    """A local equation is not certified smooth on this entire parameter box."""


class D:
    """Value and derivatives in psi, l and theta."""
    __slots__=("v","a","b","c")

    def __init__(self,v,a=0,b=0,c=0):
        self.v,self.a,self.b,self.c = v,R(a),R(b),R(c)

    def __neg__(self):
        return D(-self.v,-self.a,-self.b,-self.c)

    def __add__(self,x):
        if isinstance(x,D):
            return D(self.v+x.v,self.a+x.a,self.b+x.b,self.c+x.c)
        return D(self.v+x,self.a,self.b,self.c)

    __radd__ = __add__

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return x+(-self)

    def __mul__(self,x):
        if isinstance(x,D):
            return D(self.v*x.v,self.a*x.v+self.v*x.a,
                     self.b*x.v+self.v*x.b,self.c*x.v+self.v*x.c)
        return D(self.v*x,self.a*x,self.b*x,self.c*x)

    __rmul__ = __mul__

    def unary(self,y,g):
        return D(y,self.a*g,self.b*g,self.c*g)

    def inv(self):
        if self.v.contains(0):
            raise Wide
        return self.unary(1/self.v,-1/(self.v**2))

    def __truediv__(self,x):
        return self*x.inv() if isinstance(x,D) else self*(R(1)/x)

    def __rtruediv__(self,x):
        return self.inv()*x

    def __pow__(self,n):
        assert n>=1
        return self.unary(self.v**n,n*self.v**(n-1))

    def sqrt(self):
        if not self.v>0:
            raise Wide
        y = self.v.sqrt()
        return self.unary(y,1/(2*y))

    def atan(self):
        return self.unary(self.v.atan(),1/(1+self.v**2))

    def sin_cos(self):
        s,c = self.v.sin_cos()
        return self.unary(s,c),self.unary(c,-s)


def local(theta,psi,l):
    """Case z=1 to y=-1. Extend crossing time slightly below zero."""
    th,psi,l = D(theta,c=1),D(psi,a=1),D(l,b=1)
    r = (2*(1-th)/3).sqrt()
    K = (3*(1+th)/(1-th)).sqrt()
    si,u = psi.sin_cos()
    v = r*si
    sl,cl = l.sin_cos()
    sa,ca = (l/K).sin_cos()
    d,dp = -(1+u)*cl+v*sl,(1+u)*sl+v*cl
    a = (3-u)*ca+K*v*sa
    s = 3-a
    b = (3-u)/K*sa-v*ca
    p = -(a+3*d)/2
    w = (b-3*dp)/2
    g,gp = (d-a)/2,(b+dp)/2
    amp2 = g**2+gp**2
    sq = p**2+w**2
    U = (sq-b**2).sqrt()
    c = (-U*p-b*w)/sq
    sn = (-U*w+b*p)/sq
    if not 1+c.v>0:
        raise Wide
    T = 2*(sn/(1+c)).atan()
    m = ((r**4+(1-r*r)*amp2).sqrt()-r*r)/(1-r*r)
    ve = r*(m*(2-m)).sqrt()
    h = K*((K*b/U).atan()+(K*ve/(4-m)).atan())
    sl,cl = (T+h).sin_cos()
    f = s+b*T+(3-U)
    j = m*(gp*cl-g*sl)-ve*(g*cl+gp*sl)
    det = f.a*j.b-f.b*j.a
    if not all(z.is_finite() for q in (f,j,T,h,m) for z in (q.v,q.a,q.b,q.c)):
        raise Wide
    return f,j,T,h,m,det
