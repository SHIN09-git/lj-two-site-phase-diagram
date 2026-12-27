"""Amplitude optimization for the full atomistic comparison, via analytic majorants."""
import sys
from flint import arb as R, arb_series as Series, ctx
from verify_sign import AREA, P, Q, parameters, z, c0, data, components, rows, row_factory

ctx.cap = 3

# Deliberately rounded enclosures of retained |l|<N sums from verify_sign.py.
# The optional --rebuild switch regenerates and checks all 16 enclosures.
POINTS = {
    24576: [
        ("324.5231549526","447.2024806501","-662.0890775374","-6.711972958529"),
        ("81.09425177095","111.8006201625","-331.1692287647","-1.678937471304"),
    ],
    98304: [
        ("323.7798542846","318.8443389575","-662.3367859238","-1.678933910172"),
        ("80.93574328907","79.71108473938","-331.1995653125","-0.4197924921254"),
    ],
}


def interpolant(n,prm,rebuild):
    even,odd = [],[]
    for vals,t in zip(POINTS[n],[R(1),R("0.5")]):
        sample = [R(x,"1e-9") for x in vals]
        if rebuild:
            actual = rows(n,prm,components(*data(n,t,prm)))[0]
            assert all(x.contains(y) for x,y in zip(sample,actual))
        even.append(-(sample[0]+sample[1]+sample[3]))
        odd.append(-sample[2])
    b4 = 4*(even[0]-4*even[1])/3
    b3 = 4*(odd[0]-2*odd[1])/3
    return odd[0]-b3,even[0]-b4,b3,b4


def majorants(n,prm,chi,t):
    """Value and first two Taylor coefficients at the nonnegative argument t."""
    now,a,d = prm[:3]
    m = R(n).sqrt()
    eta = R(64)/n
    c = eta**2/4
    x = Series([t,1])
    assert eta*t*t < 1
    geom = 1/(1-eta*x**2)
    change = 4*eta*x**2+c*x**4*geom
    squared = 4+change
    f2,f3,f4 = d*n*n*m/4,d*n/(4*a),d*m/(16*a*a)

    # Errors in replacing the retained part by its degree four interpolant.
    def fmoment(r):
        return (P+2)*z(P+4-r)+now*(Q+2)*z(Q+4-r)
    grad = 64*chi/R(n)**3
    ec = f2*grad*(now*z(Q)+z(P))/2
    oc = 16*f3*grad*fmoment(3)
    pc = f4*fmoment(0)

    def even(y):
        h = 1/(1-eta*y**2)
        return (ec*eta*y**6*h+
                pc*(16*eta*c*y**6*h+c*c*y**8*h*h))
    def odd(y):
        return oc*y**5/(1-eta*y**2)
    one,half = R(1),R("0.5")
    e1,eh,o1,oh = even(one),even(half),odd(one),odd(half)
    interp = (even(x)+odd(x)+(e1+16*eh)*x**2/3+4*(e1+4*eh)*x**4/3
              +(o1+8*oh)*x/3+4*(o1+2*oh)*x**3/3)

    # Whole retained contribution on rows |l|>=N.
    def tail(u,b):
        return 6*(1+R("1e-22"))*c0(u)*AREA**b*R(n-1)**(b-u)/(u-b)
    v = now*tail(Q,0)+tail(P,0)
    def extra(k):
        return (P+2)*tail(P+2,k)+(Q+2)*now*tail(Q+2,k)
    far = (f2*(v*change+(v+extra(2))*256*x**2/n)
           +f3*extra(1)*16*x*squared+f4*extra(0)*change*(8+change))

    # Omitted Taylor terms of the actual two-body energies, all bonds.
    lin = 16*x/(a*n**2)
    hor = 64*x**2/(a*a*n**4)
    vert = squared/(a*a*n**2)
    frozen = 4/(a*a*n**2)
    total = lin+hor+vert
    assert total[0]<1
    def rest(u):
        h = u/2
        second = h*(h+1)/2
        third = second*(h+2)/3
        error = (second*hor*(2*lin+hor+2*vert)
                 +third*(total**3*(1-total)**(-h-3)+frozen**3*(1-frozen)**(-h-3)))
        return z(u)*a**(-u)*error
    high = m*n**4/2*(rest(P)+P/Q*rest(Q))
    return interp,far,high

def statistics(n,prm):
    w = data(n,R(1),prm)[1]
    chi = sum((x-y)**2 for x,y in zip(w,w[1:]+w[:1]))/AREA**2
    mu2 = sum(x*x for x in w)/n
    mu4 = sum(x**4 for x in w)/n
    # A value on this quarter gives an upper bound for the admissible |t|.
    largest = max(abs(x).lower() for x in w[:n//4])
    return chi,mu2,mu4,R(n).sqrt()/largest


def poly(b,x):
    return sum(val*x**i for i,val in enumerate(b,1))


def core(n,prm,chi,b,limit):
    def residual(t):
        return sum(majorants(n,prm,chi,t))
    def der(t):
        return poly(b,Series([t,1]))[1]+R(0,residual(abs(t))[1])
    def value(t):
        return poly(b,t)+R(0,residual(abs(t))[0])
    lower,upper,lo_gain,hi_gain = map(R,limit)
    worst = 2*b[1]+12*abs(b[2])+48*abs(b[3])+2*residual(R(2))[2]
    mid = (lower+upper)/2
    max_gain = value(mid)+der(mid)**2/(-2*worst)
    print("N",n,"curvature <=",worst.str(9),"bracket",flush=True)
    print(lower.str(7),der(lower).lower().str(8),upper.str(7),der(upper).upper().str(8),flush=True)
    print("optimum gain",value(mid).lower().str(12),max_gain.upper().str(12),flush=True)
    curvature,left,right = {24576:(-1488,"0.30","-0.31"),98304:(-1276,"0.18","-0.26")}[n]
    assert worst < curvature and der(lower)>R(left) and der(upper)<R(right)
    assert value(mid)>lo_gain and max_gain<hi_gain

def nonnegative_q(n,prm):
    """Sign of the nonquadratic contraction term, all amplitudes up to contact."""
    tau,a,d,lon,g,om,edge = prm
    assert tau>R(3)**(-(P-Q)/2)
    channels,rel = row_factory((Q,P))
    margin = R(0)
    for l in range(1,49):
        s = channels(l,0,Q,R(l)**(-Q-1))
        t = channels(l,1,P,R(l)**(-P-1))
        same,other = [tau*r-w for r,w in zip(s,t)]
        assert same>0
        prod = (om*AREA*l/2)**2/n
        coeff = 2*(same-other)-prod*same
        if l==1:
            margin = coeff
        elif coeff<0:
            margin += coeff*l**2
        else:
            assert coeff>=0
    remain = ((1+rel)*tau*c0(Q)+4*rel*(tau*c0(Q)+c0(P)))*2/R(48).sqrt()
    print("row surplus", (margin-remain).str(8))
    assert margin-remain>R(".17")


def outer(n,prm,stats,maxamp):
    chi,mu2,mu4,stop = stats
    T = R(maxamp)
    assert stop<T
    tau,a,d = prm[:3]
    m = R(n).sqrt()
    eta = R(64)/n
    nonnegative_q(n,prm)

    # Split off the first hexagon where the force weight is positive.
    assert (P+2)>(Q+2)*tau>(P+2)*R(3)**(-(P-Q)/2)
    def af(j):
        return 12*(P+2-(Q+2)*tau)-(P+2)*z(P+4-j)+(Q+2)*tau*z(Q+4-j)
    c3 = 3*d/(2*a*m)*(chi*mu4).sqrt()*af(2)/2
    c4 = 3*d/(a*a*m)*mu2*af(0)
    # Unit amplitude bounds for the full Q+H and J using the far-row error.
    row = majorants(n,prm,chi,R(1))[1][0]
    unit = [R(x,"1e-9") for x in POINTS[n][0]]
    eq = d*n*n*m/4*64*chi/R(n)**3*(tau*z(Q)+z(P))/2/(1-eta)
    qh_lower = unit[0]+unit[1]-row-eq
    j_upper = abs(unit[2])+row+c3

    # All scalar Taylor remainders for |t|>=1 are bounded by rem*|t|^3.
    xx = 16/(a*n**2)
    yy = 64/(a*a*n**4)
    zz = 4/(a*a*n**2)
    tt = xx+T*yy+zz
    assert tt*T<1
    def err(u):
        h = u/2
        sec = h*(h+1)/2
        third = sec*(h+2)/3*(1-T*tt)**(-h-3)
        return z(u)*a**(-u)*(sec*yy*(2*xx+2*zz+T*yy)+third*(tt**3+zz**3))
    rem = m*n**4/2*(err(P)+P/Q*err(Q))
    def gross(x):
        return qh_lower-c4-j_upper/x-(c3+rem)*x
    print("amplitude upper bound",T,"loss bounds",*(x.str(9) for x in
          [qh_lower,c4,j_upper,c3,rem,gross(R(2)),gross(T)]))
    x1,x2 = {24576:(342,149),98304:(287,348)}[n]
    assert gross(R(2))>x1 and gross(T)>x2


BRACKETS = {
    24576: (("0.4324","0.4334","143.30","143.50"),23),
    98304: (("0.5165","0.5170","171.12","171.18"),45),
}

if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--rebuild"]):
        raise SystemExit("Use python -B amplitude.py [--rebuild] without -O.")
    # Uniform nonnegative vertical residual from N=24576 to the limiting spacing.
    from verify_sign import e
    lower_params = parameters(24576)
    tau_hull = lower_params[0].union(e(P)/e(Q))
    nonnegative_q(24576,(tau_hull,*lower_params[1:]))
    for n,(bounds,upper) in BRACKETS.items():
        prm = parameters(n)
        stats = statistics(n,prm)
        b = interpolant(n,prm,bool(sys.argv[1:]))
        core(n,prm,stats[0],b,bounds)
        outer(n,prm,stats,upper)
