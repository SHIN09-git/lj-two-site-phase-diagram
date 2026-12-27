"""Interval enclosures of the same-sum shooting solution. Requires python-flint 0.9.0."""
import csv
from pathlib import Path
from flint import arb as R, ctx

ctx.prec = 240
SIGMA = R.pi()/2


def shoot(theta):
    assert 0 < theta < 1
    e = 1-theta
    k2 = 3*(1+theta)/e
    k = k2.sqrt()

    def eq(x):
        return 2*k/(x/k).tan() - (k2+3)/x.tan() - 2*x.tan()

    left,right = R(0),SIGMA
    for _ in range(185):
        arg = ((left+right)/2).mid()
        y = eq(arg)
        if y>0:
            left = arg
        elif y<0:
            right = arg
        else:
            break
    assert 0<left<right<SIGMA and eq(left)>0 and eq(right)<0
    assert right-left<R('1e-43')
    angle = left.union(right)
    u = angle.tan()
    x = 4*u*u/(k2+3+4*u*u)
    y = 2-x
    v = x/u
    a = x/angle.sin()
    b = y/(angle/k).cos()
    assert 0<x<1<b<2 and (3*a*a+b*b).contains(4)
    assert (v-b/k*(angle/k).sin()).contains(0)
    assert ((3+k2)*v*v-4*x*(1-x)).contains(0)
    z = 2*x-1
    on = (SIGMA-z.asin()-z*(1-z*z).sqrt())/2
    free = (2*e/3).sqrt()*(2*angle+(3*x-k2*y)*v/2)
    distance = 2*(on+free)
    ix = a*a*(angle/2+(2*angle).sin()/4)
    iy = b*b/k2*(angle/2-k*(2*angle/k).sin()/4)
    slope = 2*(3/(2*e)).sqrt()*(iy-ix)
    assert slope<0 and distance<2*SIGMA
    assert distance<(6*e).sqrt()*SIGMA
    assert distance>2*e.sqrt()*SIGMA
    return dict(theta=theta,k=k,phi=angle,x=x,y=b,a=a,edge=on,
                free=free,tau=distance,ratio=distance/SIGMA,slope=slope)


def physical(p,q):
    def z(s):
        s = R(s)/2
        return 6*s.zeta()*(s.zeta(R(1)/3)-s.zeta(R(2)/3))/R(3)**s
    p,q = R(p), R(q)
    tau = ((1-R(3)**(-1-p/2))*z(p+2))/((1-R(3)**(-1-q/2))*z(q+2))
    pp,qq = z(p),tau*z(q)
    cz = (qq-pp)/4
    c = ((R(3)**(1-q/2)-1)*qq-(R(3)**(1-p/2)-1)*pp)/8
    assert c>0 and cz>0 and (3*p+2)*pp>(3*q+2)*qq
    return (cz-c)/(cz+2*c)


def check():
    left,right = R(".82884361734681884768"),R(".82884361734681884769")
    assert shoot(left)["ratio"]>1 and shoot(right)["ratio"]<1
    t = left.union(right)
    print("tau = sigma at",t,"C_Z/C",(1+2*t)/(1-t))
    assert physical(12,"2.4")<left<right<physical(12,"2.3")
    le,re = R(".13292676456115458284"),R(".13292676456115458285")
    assert shoot(le)["x"]<R(".5")<shoot(re)["x"]
    print("gluing threshold",le.union(re))
    # Deficit and derivative at the onset from theta>0.
    for exponent in [4,7,10]:
        t = R(10)**(-exponent)
        fields = shoot(t)
        a = (2*SIGMA-fields["tau"])/t**(R(5)/2)
        b = -fields["slope"]/t**(R(3)/2)
        assert abs(a-16*R(6).sqrt()/5)<100*t
        assert abs(b-8*R(6).sqrt())<100*t
        print("small theta",exponent,a.str(10),b.str(10))
    # Test the two terms in the stage note, including both boundary pieces.
    for exponent in [3,5,8]:
        e = R(10)**(-exponent)
        measured = shoot(1-e)["ratio"]/(6*e).sqrt()
        target = 1-R.pi()**2*e/144-R.pi()**2*(31*R.pi()**2+320)*e**2/138240
        assert abs(measured-target)<e**3
        print("small epsilon",exponent,((measured-target)/e**3).str(10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
    examples = [(s,R(s)) for s in [".001",".01",".1",".25",".5",".75",".9",".99",".999"]]
    examples.extend([("Mie 12-6",physical(12,6)),("Mie 8-2.5",physical(8,"2.5")),
                     ("Mie 12-2.3",physical(12,"2.3")),("Mie 12-2.4",physical(12,"2.4"))])
    rows = []
    for label,t in examples:
        fields = shoot(t)
        vals = [x.str(16,radius=False) for x in fields.values()]
        assert all(abs(R(y)-x)<R("2e-14")*abs(x) for y,x in zip(vals,fields.values()))
        rows.append([label]+vals)
        print(label,fields["theta"].str(12),fields["ratio"].str(12))
    with Path(__file__).with_name("same_sum.csv").open("w",encoding="ascii",newline="") as file:
        out = csv.writer(file,lineterminator="\n")
        out.writerow(["case",*fields.keys()])
        out.writerows(rows)
