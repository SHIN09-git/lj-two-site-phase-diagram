"""Uniform exclusions for the positive-left negative-right ordering."""
from flint import arb as R
from bridge import PI, SUM, PHASE, TIME, HEIGHT, TWO, safe_root, angle
from equations import D, Wide

AMP=R(2,2)
BSQ=R(10,6)

def params(r):
    C=(4-3*r*r).sqrt()
    return r,C,r/C,1-r*r

def sieve(pr,psi,l):
    r,C,t,om = pr
    try:
        si,u = psi.sin_cos()
        v = r*si
        sl,cl = l.sin_cos()
        sa,ca = (l*t).sin_cos()
        a = ((3-u)*ca+C*si*sa).intersection(HEIGHT)
        s = 3-a
        B = (3-u)/C*sa-si*ca
        b = r*B
        d = (-(1+u)*cl+v*sl).intersection(SUM*2)
        dp = (1+u)*sl+v*cl
        if d>4-a or d<a-4:
            return False
        g,gp = (d-a)/2,(b+dp)/2
        p,w = -(a+3*d)/2,(b-3*dp)/2
        amp2 = (g*g+gp*gp).intersection(AMP)
        usq = (p*p+w*w-b*b).intersection(BSQ)
        usq = usq.intersection(16-(C*B)**2-3*amp2)
        U = usq.sqrt()
        sq = usq+b*b
        c = ((-U*p-b*w)/sq).intersection(SUM)
        sn = ((-U*w+b*p)/sq).intersection(PHASE)
        T = angle(sn,c).intersection(TIME)
        if l+T>PI:
            return False
        U = U.intersection(3+s+b*T)
        m = (amp2/(safe_root(r**4+om*amp2)+r*r)).intersection(TWO)
        e = safe_root(m*(2-m))
        if B+e<0:
            return False
        ve = r*e
        if not (usq+(C*B)**2-(4-m)**2-(C*e)**2).contains(0):
            return False
        if amp2>0:
            cL = ((m*g+ve*gp)/amp2).intersection(SUM)
            sL = ((m*gp-ve*g)/amp2).intersection(PHASE)
            L = angle(sL,cL).intersection(TIME)
            h = (L-T).intersection(TIME)
        else:
            h = TIME
        if r>0:
            h = h.intersection(((C*B/U).atan()+(C*e/(4-m)).atan())/t)
        if h+T>PI:
            return False
        sb,cb = (h*t).sin_cos()
        if not ((4-m)/C*sb-e*cb-B).contains(0):
            return False
        if not ((4-m)*cb+C*e*sb-U).contains(0):
            return False
        return True
    except ValueError as err:
        if str(err) in ('negative','empty intersection'):
            return False
        raise

def regular(r,psi,l):
    r,psi,l=D(r,c=1),D(psi,a=1),D(l,b=1)
    C=(4-3*r*r).sqrt()
    t=r/C
    si,u = psi.sin_cos()
    v = r*si
    sl,cl = l.sin_cos()
    sa,ca = (l*t).sin_cos()
    a = (3-u)*ca+C*si*sa
    s = 3-a
    B = (3-u)/C*sa-si*ca
    b = r*B
    d = -(1+u)*cl+v*sl
    dp = (1+u)*sl+v*cl
    g,gp = (d-a)/2,(b+dp)/2
    p,w = -(a+3*d)/2,(b-3*dp)/2
    amp2 = g*g+gp*gp
    sq=p*p+w*w
    U=(sq-b*b).sqrt()
    c=(-U*p-b*w)/sq
    sn=(-U*w+b*p)/sq
    if not 1+c.v>0:
        raise Wide
    T=2*(sn/(1+c)).atan()
    m=amp2/((r**4+(1-r*r)*amp2).sqrt()+r*r)
    e=(m*(2-m)).sqrt()
    ve=r*e
    cL=(m*g+ve*gp)/amp2
    sL=(m*gp-ve*g)/amp2
    if not 1-cL.v>0:
        raise Wide
    h=PI-2*(sL/(1-cL)).atan()-T
    sb,cb=(h*t).sin_cos()
    f=s+b*T+3-U
    j=B-(4-m)/C*sb+e*cb
    det=f.a*j.b-f.b*j.a
    if not all(z.is_finite() for q in (f,j,T,h,m,B) for z in (q.v,q.a,q.b,q.c)):
        raise Wide
    return f,j,T,h,m,det,B
