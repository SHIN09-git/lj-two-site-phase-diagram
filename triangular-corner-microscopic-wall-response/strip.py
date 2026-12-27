"""Direct row/color averages of the retained atomistic Taylor terms on trial strips."""
import csv
from math import exp, expm1, pi, sqrt, tanh
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from bond_rows import AREA, E, Z, channels, cube, harmonic_delta, pair, quartic


def model(p,q):
    tau = E(p)/E(q)
    a = tau**(1/(p-q))
    d = p*a**(-p-2)
    h = d*(tau*3**(-q/2)*Z(q/2)-3**(-p/2)*Z(p/2))/24
    alpha = d*((3*p+2)*Z(p/2)-(3*q+2)*tau*Z(q/2))/16
    g = 3*d*(p-q)*tau*E(q)/(8*a)
    om = sqrt(2/(9*h))
    edge = pi/(2*om)
    return tau,d,h,alpha,g,om,edge


def current(p,q,delta):
    tau,d,*_ = model(p,q)
    power = (p+2)/(p-q)
    coef = .75*d*E(q)*tau
    s = brentq(lambda t:coef*exp(power*t)*(-expm1(-t))-delta**2,0,.5,xtol=1.e-20)
    now = tau*exp(-s)
    dn = d*exp(power*s)
    a = now**(1/(p-q))
    beta = 27*dn*((p+2)*E(p+2)-(q+2)*now*E(q+2))/(32*a*a)
    return now,dn,a,beta


def response(p,q,outer=np.inf):
    _,_,_,alpha,g,om,edge = model(p,q)
    assert outer > edge
    li,lo = sqrt(4/(3*alpha)),sqrt(16/(9*alpha))
    amp = g*(2/9)*om/(4*alpha*om**2+4/3)
    tail = 2*om*amp/(li/tanh(li*edge)+lo/tanh(lo*(outer-edge)))

    def w(s):
        t = np.abs(s)
        v = np.minimum(t,edge)
        first = amp*np.sin(2*om*v)+tail*np.sinh(li*v)/np.sinh(li*edge)
        decay = np.exp(-lo*np.maximum(0.,t-edge))
        cut = np.expm1(-2*lo*(outer-t))/np.expm1(-2*lo*(outer-edge))
        return np.sign(s)*np.where(t<edge,first,tail*decay*cut)
    return w,amp,tail,lo


def target(p,q):
    _,_,h,alpha,g,om,edge = model(p,q)
    w,amp,tail,lo = response(p,q)
    inner = 2*quad(lambda s:float(w(s))**2,0,edge)[0]
    cap = 2*inner/3+8*tail**2/(9*lo)
    gain = g*(2/9)*om*(amp*edge/2+2*om*tail/(4*om**2+4/(3*alpha)))
    beta = current(p,q,0)[-1]
    bare = beta*pi*sqrt(2*h)/6*(1/6-16/9)
    return np.array([cap,gain-cap,-2*gain,bare,gain])*2/AREA


def geometry(p,q,n,m):
    assert n%12==0
    *_,om,edge = model(p,q)
    outer = m*AREA/4
    assert outer>edge
    y = np.arange(n)
    s = ((y+n//4)%(n//2)-n//4)*(m*AREA/n)
    x = np.sin(np.clip(om*s,-pi/2,pi/2))*np.where((y+n//4)%(n)<n//2,1,-1)
    f = np.stack([x,np.ones_like(x),-np.ones_like(x)])
    amp = response(p,q,outer)[0](s)
    amp[np.abs(s)>=outer] = 0
    return f,s,amp


def shrink(f,amp,m):
    ratio = np.sqrt(1-(amp/m)**2)
    b = -f*amp**2/(1+ratio)
    g = f+b/m**2
    patch = np.maximum(1-4*g**2,0.)**2
    scale = -b.mean()/patch.mean()
    b += scale*patch
    moved = f+b/m**2
    assert max(abs(moved.mean()),abs(f.mean()),abs(amp.mean())) < 2.e-13
    assert np.max(moved**2+(amp/m)**2)<1+2.e-14
    return moved,b,scale


def values(p,q,n,m,terms=36):
    now,d,a,beta = current(p,q,m/n)
    f,s,amp = geometry(p,q,n,m)
    moved,b,_ = shrink(f,amp,m)
    u = np.broadcast_to(amp/m,f.shape)
    vert,hor,mix,four = channels(p,q,now,n,terms)
    cap = harmonic_delta(vert,d,m,f,b)
    el = d*n*n*m/4*np.sum(hor*pair(u,u))
    cubic = d*n*m/(4*a)*np.sum(mix*cube(u,moved))
    bare = m*(d/(16*a*a)*np.sum(four*quartic(f))-beta*(8/9)**2)
    d4 = m*d/(16*a*a)*np.sum(four*(quartic(moved)-quartic(f)))
    gain = -(cap+el+cubic+d4)
    return np.array([cap,el,cubic,bare,gain])


def controls():
    rng = np.random.default_rng(846)
    n = 96
    p,q = 8.,2.5
    now,d,a,beta = current(p,q,1/sqrt(n))
    vert,hor,mixed,four = channels(p,q,now,n)
    assert abs(2*vert[1].sum()-(now*E(q)-E(p))) < 2.e-13
    assert abs(2*four[1].sum()-((p+2)*E(p+2)-(q+2)*now*E(q+2))) < 2.e-12
    f,u,b = rng.normal(size=(3,3,n))
    for block,ij in [(pair(f,u),(1,1)),(cube(u,f),(2,1)),(quartic(f),(4,0))]:
        for r in [(1,2),(0,-1),(0,0),(2,n-1)]:
            pos = tuple(-x for x in r)
            direct = ((np.roll(f,pos,(0,1))-f)**ij[0]*(np.roll(u,pos,(0,1))-u)**ij[1]).mean()
            assert abs(block[r]-direct)<1.e-12
    m = sqrt(n)
    direct = d*n*n/(2*m)*np.sum(vert*pair(f+b/(2*m*m),b))
    assert abs(harmonic_delta(vert,d,m,f,b)-direct) < 2.e-10
    # Check the positive-row folding against independently truncated direct sums.
    for i,j in [(1,0),(1,1),(4,0),(30,2)]:
        rows = i+n*np.arange(-80,81)[:,None]
        x = 3*np.arange(-1800,1801)+1.5*(rows%2)+j
        y = rows*AREA
        r2 = x*x+y*y
        v = now*r2**(-q/2-1)-r2**(-p/2-1)
        extra = (p+2)*r2**(-p/2-2)-(q+2)*now*r2**(-q/2-2)
        actual = [x[j,i] for x in (vert,hor,mixed,four)]
        ref = [z.sum() for z in (v,v+extra*y*y,extra*y,extra)]
        np.testing.assert_allclose(actual,ref,rtol=2.e-12,atol=2.e-11)
    # Asymmetric displacement forces an actual correction of the vertical mean.
    n = 1536
    m = sqrt(n)
    f,s,_ = geometry(p,q,n,m)
    amp = s*np.exp(-s*s)
    amp[n//4:3*n//4] = 0.
    amp += np.exp(-(s-.3)**2)*(np.arange(n)<n//4)
    amp -= amp.mean()
    moved,b,scale = shrink(f,amp,m)
    assert abs(scale)>1.e-3 and np.max(np.abs(b))<10
    for p,q in [(12,6),(10,4),(8,2.5)]:
        np.testing.assert_allclose(values(p,q,n,m),values(p,q,n,m,60),
                                   atol=1.e-7,rtol=2.e-9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    controls()
    rows = []
    for p,q in [(12,6),(10,4),(8,2.5)]:
        pred = target(p,q)
        print(p,q,"target",pred,flush=True)
        for i in [7,9,11,13,15]:
            n = 12*2**i
            actual = values(p,q,n,sqrt(n))
            print(n,actual,flush=True)
            rows.append([p,q,n,*[f"{x:.12g}" for x in np.r_[actual,pred]]])
    with Path(__file__).with_name("strips.csv").open("w",encoding="ascii",newline="") as file:
        names = ["cap","elastic","mixed","bare","gain"]
        out = csv.writer(file,lineterminator="\n")
        out.writerow(["p","q","N",*names,*["limit_"+name for name in names]])
        out.writerows(rows)
