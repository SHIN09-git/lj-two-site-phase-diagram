"""Enclose all possible interior bridges by subdividing two angles, with Arb balls."""
from flint import arb as R, ctx

ctx.prec = 240
PI = R.pi()
ZERO = R(0)
ONE = R(1)
SUM = R(0,1)
PHASE = R("0.5","0.5")
TWO = R(1,1)
HEIGHT = R(3,1)
TIME = PI*PHASE


def safe_root(x):
    if x<0:
        raise ValueError("negative")
    if not x>0:
        b = x.abs_upper().sqrt()/2
        return R(b,b.abs_upper())
    return x.sqrt()


def angle(sn,cs):
    # sin(T)>=0. Avoid inverse cosine at either endpoint.
    if cs>0:
        return 2*(sn/(1+cs)).atan()
    if cs<0:
        return PI-2*(sn/(1-cs)).atan()
    if sn>0:
        return PI/2-(cs/sn).atan()
    return TIME


def params(th):
    return ((2*(1-th)/3).sqrt(),(3*(1+th)/(1-th)).sqrt())


def feasible(prm,j,k,psi,l):
    r,K = prm
    try:
        si,u = psi.sin_cos()
        v = r*si
        sl,cl = l.sin_cos()
        sa,ca = (l/K).sin_cos()
        d,dp = (-j-u)*cl+v*sl,(j+u)*sl+v*cl
        a = (3-j*u)*ca+j*K*v*sa
        s = (j*(3-a)).intersection(SUM)
        if j==-1 and s<0:
            return False
        b = j*(3-j*u)/K*sa-v*ca
        y = ((s-j-d)/2).intersection(SUM)
        yp = (b-dp)/2
        if j==1:
            x,xp,z,zp = ((s-1+d)/2).intersection(SUM),(b+dp)/2,ONE,ZERO
        else:
            x,xp,z,zp = -ONE,ZERO,((s+1+d)/2).intersection(SUM),(b+dp)/2
        if k==-1:
            p,w,g,gp = 3*y-s,3*yp-b,x-z,xp-zp
        else:
            p,w,g,gp = 3*x-s,3*xp-b,z-y,zp-yp
        amp2 = (g**2+gp**2).intersection(R(2,2))
        sq = p**2+w**2
        usq = (sq-b**2).intersection(R(10,6))
        usq = usq.intersection(16-(K*b)**2-3*amp2)
        U = usq.sqrt()
        denom = usq+b**2
        c = ((k*U*p-b*w)/denom).intersection(SUM)
        sn = ((k*U*w+b*p)/denom).intersection(PHASE)
        T = angle(sn,c).intersection(TIME)
        if l+T>PI:
            return False
        if not (s+b*T-k*(3-U)).contains(0):
            return False
        m = ((safe_root(r**4+(1-r*r)*amp2)-r*r)/(1-r*r)).intersection(TWO)
        ve = r*safe_root(m*(2-m))
        if k*(b+ve)>0:
            return False
        h = (-k*K*((K*b/U).atan()+(K*ve/(4-m)).atan())).intersection(TIME)
        if h+T>PI or (j==-1 and k==1 and l+h+T>PI):
            return False
        sh,ch = h.sin_cos()
        ct,st = c*ch-sn*sh,sn*ch+c*sh
        if not (g*ct+gp*st-m).contains(0):
            return False
        if not (gp*ct-g*st+k*ve).contains(0):
            return False
        return True
    except ValueError as err:
        if str(err) in ("empty intersection","negative"):
            return False
        raise


def scan(theta,j,k,depth=14):
    prm = params(theta)
    stack = [(0,0,0)]
    hits = []
    calls = 0
    while stack:
        a,b,n = stack.pop()
        unit = PI/(2**(n+1))
        psi = unit*R(2*a+1,1)
        if j==-1:
            psi /= 2
        l = unit*R(2*b+1,1)
        calls += 1
        if not feasible(prm,j,k,psi,l):
            continue
        if n==depth:
            hits.append((a,b))
            continue
        stack.extend((2*a+x,2*b+y,n+1) for x in (0,1) for y in (0,1))
    return hits,calls
