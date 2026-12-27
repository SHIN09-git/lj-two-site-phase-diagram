"""Near the degenerate end: interval roots, two cost formulas and residuals."""
import csv
from pathlib import Path
from math import factorial
from flint import arb as R,ctx
from certify import cost,SIGMA
from same_sum import shoot
from strong import scan,system,determinant,D,PI


def long_sinc(q):
    # Use 22 terms and the same integral-remainder bound as strong.py.
    t=q.v
    n=22
    z=t.abs_upper()
    val=R(0,z**(2*n)/factorial(2*n+1))
    der=R(0,z**(2*n-1)*(2*n)/factorial(2*n+1))
    for j in range(n):
        val+=(-1)**j*t**(2*j)/factorial(2*j+1)
        if j:
            der+=(-1)**j*(2*j)*t**(2*j-1)/factorial(2*j+1)
    return q.unary(val,der)


def fields(w):
    # Start from the full compact box, then apply the mean-value equations.
    tested,depth,box,det=scan(w)
    for _ in range(25):
        base=[b.mid() for b in box]
        jac=system(w,*box,sinc=long_sinc)
        v=[f.v for f in system(w,*base,sinc=long_sinc)]
        det=determinant(*jac)
        assert det<0
        def correction(k):
            new=[]
            for a,f in zip(v,jac):
                row=[f.a,f.b,f.c]
                row[k]=a
                new.append(D(0,*row))
            return determinant(*new)/det
        box=[b.intersection(x-correction(k)) for k,(x,b) in enumerate(zip(base,box))]
        if max(b.rad() for b in box)<R('1e-56'):
            break
    assert max(b.rad() for b in box)<R('1e-54')
    assert all(f.v.contains(0) for f in system(w,*box,sinc=long_sinc))
    Z,X,Y=box
    r=w*w
    theta=1-3*r*r/2
    u,l,T=r*Z,PI-w*X,w*Y
    psi=u.acos()
    chi,H,B=cost(theta,psi,l,T)
    endpoint=psi+r*(4*l+2*T)-3*(1-r*r)*(B+psi.sin())
    assert endpoint.overlaps(chi)
    return [theta,chi,u,l,T,H,B]


def check():
    ctx.prec=240
    p=PI.sqrt()
    c=[SIGMA,0,3*PI/4,0,3*PI**2/4,-3*p**3/2,(p**6+12*PI)/16,
       9*p**5/32,(-19*p**8-52*p**4)/64,(7491*p**7+1920*p**3)/5120,
       (-6*p**10-4633*p**6)/1920]
    rows=[]
    for n in [4,5,6,7,8,9,10,11,12]:
        w=R(1)/2**n
        t,chi,u,l,T,H,B=fields(w)
        ratio=(chi-SIGMA)/shoot(t)['tau']
        def residual(k):
            return (chi-sum(f*w**j for j,f in enumerate(c[:k+1])))/w**(k+1)
        last=residual(10)
        assert abs(last)<300
        assert abs(residual(4)-c[5])<10*w
        limit=(ratio-R(1)/2-PI*w**2/2+p*w**3)/w**4
        assert abs(limit-R(1)/2-3*PI**2/64-3*p**3*w/16)<8*w*w
        vals=[w,t,chi,ratio,u,l,T,H,B,residual(4),residual(9),last]
        out=[x.str(18,radius=False) for x in vals]
        assert all(abs(R(q)-v)<R('1e-13') for q,v in zip(out,vals))
        print(n,ratio.str(10),residual(4).str(10),residual(9).str(10),last.str(10))
        rows.append(out)
    with Path(__file__).with_name("high.csv").open("w",encoding="ascii",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(["rho","theta","chi","ratio","u","l","T","H","B",
                         "scaled_remainder_4","scaled_remainder_9","scaled_remainder_10"])
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
