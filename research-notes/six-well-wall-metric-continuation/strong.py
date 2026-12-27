"""The scaled endpoint with w=sqrt(r), including w=0. Interval arithmetic only."""
from flint import arb as R, ctx
from bridge import PI
from equations import D


def sinc(x):
    # sin(t)/t = integral_0^1 cos(st) ds. Taylor remainders also for d/dt.
    t=x.v
    y=t*t
    z=t.abs_upper()
    val=1-y/6+y**2/120-y**3/5040+R(0,z**8/362880)
    slope=-t/3+t*y/30-t*y**2/840+R(0,z**7/45360)
    return x.unary(val,slope)


def trig(w,x,sinc=sinc):
    # sin(w x)/w and (cos(w x)-1)/w^2, also defined at w=0.
    return x*sinc(x*w), -(x*sinc(x*w/2))**2/2


def system(w,z,x,y,sinc=sinc):
    r=w*w
    C=(4-3*r*r).sqrt()
    Z,X,Y=D(z,a=1),D(x,b=1),D(y,c=1)
    u=Z*r
    l=PI-X*w
    nu=(1-u*u).sqrt()
    q=l*r/C
    E=nu*l*sinc(q)-(3-u)*r*(l/C*sinc(q/2))**2/2
    B=(3-u)*q/C*sinc(q)-nu*q.sin_cos()[1]
    sx,cx=trig(w,X,sinc)
    sy,cy=trig(w,Y,sinc)
    A=3+B*r*w*Y/2
    f=Z-E+B*w*Y/2
    g=(1+u)*sx-nu*w*(1+cx*r)-2*A*sy/3-B*w*(3+2*cy*r)/3
    h=Z+(1+u)*cx+nu*w*sx-2*A*cy/3-B*w*Y/6+2*B*w*sy/3
    return f,g,h


def determinant(f,g,h):
    return (f.a*(g.b*h.c-g.c*h.b)+f.b*(g.c*h.a-g.a*h.c)
            +f.c*(g.a*h.b-g.b*h.a))


def hull(cells):
    result=list(cells[0])
    for cell in cells[1:]:
        for k in range(3):
            result[k]=result[k].union(cell[k])
    return result


def scan(w,verbose=False):
    cells=[(R(0).union(PI),R(0).union(R('5.5')),R(0).union(R('2.6')))]
    tested=0
    for j in range(10):
        out=[]
        for cell in cells:
            tested+=1
            if all(f.v.contains(0) for f in system(w,*cell)):
                out.append(cell)
        assert out
        cover=hull(out)
        det=determinant(*system(w,*cover))
        if verbose:
            print(j,tested,len(out),*(q.str(3) for q in cover),det.str(4))
        if det<0:
            return tested,j,cover,det
        cells=[]
        for cell in out:
            halves=[(q.lower().union(q.mid()),q.mid().union(q.upper())) for q in cell]
            cells.extend((z,x,y) for z in halves[0] for x in halves[1] for y in halves[2])
    raise RuntimeError('No uniqueness enclosure')


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    ctx.prec=96
    end=(R(1)/128).sqrt()
    for i in range(4):
        w=R(i).union(R(i+1))*end/4
        tested,depth,cover,det=scan(w)
        assert det < R('-.7')
        print(i,tested,depth,'det upper',det.upper().str(7))
