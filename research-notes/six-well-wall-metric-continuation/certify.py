"""Finite-parameter certificates via exhaustion, uniqueness and mean-value enclosures."""
import csv
from pathlib import Path
from flint import arb as R,ctx
from same_sum import shoot, physical, SIGMA
from bridge import scan, PI, params
from equations import local

ctx.prec = 240


def cover(theta,j,k,depth):
    hits,calls = scan(theta,j,k,depth)
    if not hits:
        return None,calls
    balls = [R(min(row)).union(R(max(row)+1))*PI/(2**depth) for row in zip(*hits)]
    if j==-1:
        balls[0] /= 2
    return balls,calls


def refine(theta,u,v):
    # All surviving points in this box lie on this single smooth branch.
    for _ in range(16):
        f,j,T,h,m,det = local(theta,u,v)
        assert det>0 and m.v>0 and m.v<2 and (T.v>-1 and T.v<2)
        x,y = u.mid(),v.mid()
        F,H = local(theta,x,y)[:2]
        u = u.intersection(x-(j.b*F.v-f.b*H.v)/det)
        v = v.intersection(y-(f.a*H.v-j.a*F.v)/det)
        if max(u.rad(),v.rad())<R("1e-31"):
            break
    assert u.rad()+v.rad()<R("1e-27")
    f,j,T,h,m,det = local(theta,u,v)
    assert f.v.contains(0) and j.v.contains(0)
    assert T.v>0 and T.v<PI and h.v.overlaps(v) and m.v.overlaps(1+u.cos())
    return u,v,T.v


def integral(a,b,omega,t):
    """Integral of (a cos(omega s) + b sin(omega s))^2 from 0 to t."""
    u = 2*omega*t
    return (a*a+b*b)*t/2+(a*a-b*b)*u.sin()/(4*omega)+a*b*(1-u.cos())/(2*omega)


def cost(theta,psi,l,T):
    r,K = params(theta)
    si,u = psi.sin_cos()
    v = r*si
    sl,cl = l.sin_cos()
    sa,ca = (l/K).sin_cos()
    d,dp = -(1+u)*cl+v*sl,(1+u)*sl+v*cl
    a = (3-u)*ca+K*v*sa
    b = (3-u)/K*sa-v*ca
    edge = (psi-u*si)/2
    face = r*(4*l-(integral(3-u,K*v,1/K,l)+3*integral(-1-u,v,R(1),l))/4)
    center = r*(4*T-(integral(a,-b,R(1),T)+3*integral(d,dp,R(1),T))/4)
    chi = 2*(edge+face)+center
    sm,cm = (T/2).sin_cos()
    height = (a*cm-b*sm)/3
    assert (3-a+b*T/2).contains(0)
    assert (d*cm+dp*sm-height).contains(0)
    assert (dp*cm-d*sm-a*sm-b*cm).contains(0)
    return chi,height,b/r


def prove(name,theta,depth=18):
    fields = shoot(theta)
    tau,X = fields["tau"],fields["x"]
    count = 0
    for j,k in [(-1,1),(-1,-1),(1,1),(1,-1)]:
        hull,calls = cover(theta,j,k,depth)
        count += calls
        if (j,k)!=(1,-1):
            assert hull is None
    if X<R(".5"):
        assert hull is None
        chi = 2*tau-SIGMA
        path = "edge"
        psi = (2*X-1).acos()
        l = 2*fields["phi"]
        T,height,speed = R(0),R(1),R(1)
    else:
        assert X>R(".5") and hull
        psi,l,T = refine(theta,*hull)
        chi,height,speed = cost(theta,psi,l,T)
        path = "interior"
    assert SIGMA < chi < tau+SIGMA
    vals = [theta,tau/SIGMA,chi/SIGMA,psi,l,T,height,speed]
    out = [x.str(14,radius=False) for x in vals]
    assert all(abs(v-R(z))<R("1e-12") for v,z in zip(vals,out))
    print(name,count,path,chi.str(14),speed.str(12),flush=True)
    return [name,path,count,*out]

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    examples = [(s,R(s)) for s in [".01",".05",".1",".13",".1329",".133",".135",
                ".15",".2",".25",".3",".35",".4",".5",".6",".7",".75",".8",
                ".85",".9",".95",".99",".999",".9999"]]
    examples.extend([("Mie 12-6",physical(12,6)),("Mie 8-2.5",physical(8,"2.5")),
                     ("Mie 12-2.3",physical(12,"2.3")),("Mie 12-2.4",physical(12,"2.4"))])
    rows = [prove(name,t,21 if name in (".1329",".133") else 18) for name,t in examples]
    with Path(__file__).with_name("opposite.csv").open("w",encoding="ascii",newline="") as file:
        out = csv.writer(file,lineterminator="\n")
        out.writerow(["case","path","boxes","theta","tau_over_sigma","chi_over_sigma",
                      "psi","left_face_time","T","height","center_Sdot_over_r"])
        out.writerows(rows)
