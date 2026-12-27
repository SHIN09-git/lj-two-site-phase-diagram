"""Interval test of two finite 8--2.5 atomistic comparisons; python-flint 0.9.0."""
import sys
from flint import arb as R, arb_poly as Poly, ctx

ctx.prec = 124
P,Q = R(8),R("2.5")
AREA = R(3).sqrt()/2
PI = R.pi()


def z(t):
    s = t/2
    return 6*s.zeta()*(s.zeta(R(1)/3)-s.zeta(R(2)/3))/R(3)**s


def e(t):
    return z(t+2)*(1-R(3)**(-1-t/2))


def parameters(n):
    tau = e(P)/e(Q)
    a = tau**(1/(P-Q))
    d = P*a**(-P-2)
    h = d*(tau*R(3)**(-Q/2)*z(Q)-R(3)**(-P/2)*z(P))/24
    lon = d*((3*P+2)*z(P)-(3*Q+2)*tau*z(Q))/16
    g = 3*d*(P-Q)*tau*e(Q)/(8*a)
    om = (2/(9*h)).sqrt()
    edge = PI/(2*om)
    # Actual negative optical mass per N^2. Strictly decreasing below tau_z.
    mult = 3*P*e(Q)/4

    def gap(t):
        return mult*t**(-(P+2)/(P-Q))*(tau-t)-R(1)/n
    left,right = R(".8"),R(".95")
    assert gap(left)>0 and gap(right)<0
    for _ in range(93):
        mid = ((left+right)/2).mid()
        check = gap(mid)
        if check>0:
            left = mid
        elif check<0:
            right = mid
        else:
            break
    assert right-left<R("1e-25") and gap(left)>0 and gap(right)<0
    now = left.union(right)
    an = now**(1/(P-Q))
    dn = P*an**(-P-2)
    return now,an,dn,lon,g,om,edge


def data(n,amplitude,prm):
    now,a,d,lon,g,om,edge = prm
    m = R(n).sqrt()
    outer = m*AREA/4
    li,lo = (4/(3*lon)).sqrt(),(16/(9*lon)).sqrt()
    amp = g*(R(2)/9)*om/(4*lon*om*om+R(4)/3)
    length = lo*(outer-edge)
    tail = 2*om*amp/(li/(li*edge).tanh()+lo/length.tanh())
    bound = 2*om*amp+tail*li/(li*edge).tanh()
    assert 0<amplitude<=1 and amp+tail<8 and bound<8 and tail*lo/length.tanh()<8
    first,second = tail/(li*edge).sinh(),tail/length.sinh()
    # Positive quarter. Build remaining rows by reflection, including the endpoints.
    dx = AREA/m
    x,w = [],[]
    for i in range(n//4+1):
        s = i*dx
        if s<edge:
            x.append((om*s).sin())
            w.append(amplitude*(amp*(2*om*s).sin()+first*(li*s).sinh()))
        else:
            assert s>edge
            x.append(R(1))
            w.append(amplitude*second*(lo*(outer-s)).sinh() if i<n//4 else R(0))
    x = x+x[-2:0:-1]
    x += [-a for a in x]
    w = 2*(w+[-a for a in w[-2:0:-1]])
    assert len(w)==len(x)==n
    shrink = [(1-t*t/n).sqrt() for t in w]
    shift = [-t*t/(1+v) for t,v in zip(w,shrink)]
    return x,w,shrink,shift


def multiply(x,y):
    return [a*b for a,b in zip(x,y)]


def plus(x,y,weight=1):
    return [a+weight*b for a,b in zip(x,y)]


def corr(x,y):
    """Poly coefficients of sum_j x[j] y[j+i] with circular indices."""
    n = len(x)
    product = Poly([x[0]]+x[:0:-1])*Poly(y)
    return product.truncate(n)+product.right_shift(n)


def reverse(p,n):
    return Poly([p[0]]+[p[i] for i in range(n-1,0,-1)])


def sym(p,n):
    return p+reverse(p,n)


def asym(p,n):
    return p-reverse(p,n)


def same_pair(x,y):
    n = len(x)
    c = corr(x,y)
    return Poly([2*c[0]]*n)-sym(c,n)


def components(x,w,shr,shift):
    """Return (same-color sum, all-color sum) of four differences, without 1/(3N)."""
    n = len(x)
    ones = [R(1)]*n
    mid = [(1+v)/2 for v in shr]
    mx,bx = multiply(mid,x),multiply(shift,x)
    cv = corr(mx,bx)
    cs = corr(mid,shift)
    vert_same = Poly([2*cv[0]+4*cs[0]]*n)-sym(cv+2*cs,n)
    vert_all = Poly([6*cv[0]+12*cs[0]]*n)-sym(cv,n)
    hor = 3*same_pair(w,w)
    moved = multiply(shr,x)
    wx = multiply(w,moved)
    ws = multiply(w,shr)
    of_squares = plus(multiply(moved,moved),multiply(shr,shr),2)
    r1,r2,r3 = corr(of_squares,w),corr(moved,wx),corr(shr,ws)
    mixed_same = asym(r1-2*r2-4*r3,n)
    mixed_all = asym(3*r1-2*r2,n)

    def fourth(u,v):
        us,vs = multiply(u,u),multiply(v,v)
        u3,v3 = multiply(us,u),multiply(vs,v)
        c1,c2 = corr(u,u3),corr(v,v3)
        s = plus(us,vs,2)
        same = Poly([2*c1[0]+4*c2[0]]*n)-4*sym(c1+2*c2,n)+6*(corr(us,us)+2*corr(vs,vs))
        total = Poly([6*c1[0]+12*c2[0]]*n)-4*sym(c1,n)+6*corr(s,s)
        return same,total
    fixed,base = fourth(x,ones)
    changed,move = fourth(moved,shr)
    return [(vert_same,vert_all),(hor,3*hor),(mixed_same,mixed_all),
            (changed-fixed,move-base)]

def c0(t):
    zt = t/2+1
    return PI.sqrt()*(zt-R(".5")).gamma()/(3*zt.gamma()*AREA**(t+1))


def row_factory(powers):
    rel = R("1e-22")
    rate = 2*PI*(R(3)/4)*AREA/3
    assert 2*(R(16)/7)**6*(-49*rate).exp()/(1-(-rate).exp()) < rel
    coeff = [c0(t) for t in powers]

    def channels(l,index,t,power):
        # Constant tangential reciprocal mode plus the nonzero terms l*j<=48.
        if l==0:
            return R(0),(1-R(3)**(-t-2))*(t+2).zeta()
        value = coeff[index]*power
        a0,a1 = value+R(0,rel*value),value+R(0,rel*value)
        if l<=48:
            b = t/2+1
            u = b-R(".5")
            scale = 4*PI.sqrt()/(R(3)**(2*b)*b.gamma())
            for j in range(1,48//l+1):
                arg = PI*j*3/(l*AREA)
                add = (-1)**(j*l)*scale*arg**u*(2*PI*j*l*AREA/3).bessel_k(u)
                a0 += add
                a1 += add if j%3==0 else -add/2
        return a0,a1
    return channels,rel


def rows(n,prm,blocks):
    """Enclose all rows 0 <= |l| < n. Negative rows have equal contributions."""
    now,a,d = prm[:3]
    m = R(n).sqrt()
    powers = (Q,P,Q+2,P+2)
    channels,rel = row_factory(powers)
    total = [R(0) for _ in range(4)]
    for l in range(n):
        r = R(max(l,1))
        pq,pp = 1/(r**3*r.sqrt()),1/r**9
        inverse = 1/(r*r)
        masses = (pq,pp,pq*inverse,pp*inverse)
        aq,ap,bq,bp = [channels(l,i,t,masses[i]) for i,t in enumerate(powers)]
        y = l*AREA
        for k in (0,1):
            v = now*aq[k]-ap[k]
            force = (P+2)*bp[k]-(Q+2)*now*bq[k]
            weights = (v,v+force*y*y,force*y,force)
            for i,weight in enumerate(weights):
                same,all_shifts = blocks[i]
                x = same[l] if k==0 else all_shifts[l]-same[l]
                total[i] += weight*x*(1 if l==0 else 2)
    factors = [d*n*n/(2*m),d*n*n/(4*m),d*n/(4*a),m*d/(16*a*a)]
    main = [v*scale/(3*n) for v,scale in zip(total,factors)]

    def tail(t,order):
        return 6*(1+rel)*c0(t)*AREA**order*R(n-1)**(order-t)/(t-order)
    v = now*tail(Q,0)+tail(P,0)

    def extra(order):
        return (P+2)*tail(P+2,order)+(Q+2)*now*tail(Q+2,order)
    assert n>=1536 and 64/(1+(1-R(64)/n).sqrt())<33
    loss = [132*v,256*(v+extra(2)),64*extra(1),16*extra(0)]
    omitted = sum(b*c for b,c in zip(loss,factors))
    return main,omitted


def higher(n,prm):
    """Taylor majorant for the actual power laws, both samples, full lattice."""
    a = prm[1]
    x = 16/(a*n**2)
    y = 64/(a*a*n**4)
    b = 4/(a*a*n**2)
    total = x+y+b
    assert total<1
    def term(t):
        h = t/2
        second = h*(h+1)/2
        third = second*(h+2)/3*(1-total)**(-h-3)
        return z(t)*a**(-t)*(second*y*(2*x+2*b+y)+third*(total**3+b**3))
    return R(n).sqrt()*n**4/2*(term(P)+P/Q*term(Q))


def verify(n,amplitude):
    prm = parameters(n)
    sample = data(n,amplitude,prm)
    blocks = components(*sample)
    main,tail = rows(n,prm,blocks)
    error = higher(n,prm)
    gain = -sum(main)+R(0,error+tail)
    print("cell",n,"amplitude",float(amplitude),flush=True)
    print("Q,H,J,P changes",*(x.str(13) for x in main),flush=True)
    print("omitted rows",tail.str(8),"higher orders",error.str(8),flush=True)
    print("retained gain",(-sum(main)).str(15),"full gain",
          gain.lower().str(12),gain.upper().str(12),flush=True)
    return gain

def controls():
    # Check all terms by direct loops on a nonsymmetric, nonphysical test vector.
    n = 13
    x = [R((i*i+3*i+7)%19-8)/11 for i in range(n)]
    w = [R((8*i+4)%11-5)/2 for i in range(n)]
    shr = [R(15-i%4)/16 for i in range(n)]
    shift = [n*(a-1) for a in shr]
    blocks = components(x,w,shr,shift)

    def fields(i,j):
        f = (x[i],R(1),R(-1))[j]
        return f*(1+shr[i])/2,f*shift[i],w[i],f*shr[i],f
    for l in range(n):
        sums = [[R(0),R(0)] for _ in range(4)]
        for k in range(3):
            for i in range(n):
                for j in range(3):
                    left = fields(i,j)
                    right = fields((i+l)%n,(j+k)%3)
                    v,b,u,g,f = [y-x for x,y in zip(left,right)]
                    for idx,val in enumerate([v*b,u*u,u*g*g,g**4-f**4]):
                        if k==0:
                            sums[idx][0] += val
                        sums[idx][1] += val
        for pair,ref in zip(blocks,sums):
            for a,b in zip(pair,ref):
                assert b.overlaps(a[l]) and a[l].rad()<R("1e-28")


CASES = [
    (1536,1,"-475","-427"),
    (24576,1,"-103.47","-102.38"),
    (98304,1,"21.29","21.49"),
    (24576,"0.5","139.41","140.50"),
    (98304,"0.5","170.87","171.07"),
]

if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--quick"]):
        raise SystemExit("Use python -B verify_sign.py [--quick] without -O.")
    controls()
    for n,t,lower,upper in CASES[:1] if sys.argv[1:] else CASES:
        gain = verify(n,R(t))
        assert R(lower) < gain < R(upper)
