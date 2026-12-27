"""The single interior reversal of total color, with independent signs and bounds."""
from flint import arb as R, ctx
from certify import cover, refine, cost
from same_sum import physical, SIGMA

ctx.prec=240


def equation(theta):
    c2=2*(1+theta)
    u=c2/(3+(9+c2*(c2-1)).sqrt())
    k=(3*c2/(4-c2)).sqrt()
    return k*(1-u/3).acos()+((1+u)*(R(3)/7).sqrt()).acos()-(-1/R(21).sqrt()).acos()


def check():
    left,right=R('.39781515791750912637'),R('.39781515791750912638')
    assert equation(left)<0<equation(right)
    theta=left.union(right)
    print('reversal',theta.str(23))
    for t,sign in [(R('.35'),1),(R('.4'),-1)]:
        box,n=cover(t,1,-1,18)
        psi,l,T=refine(t,*box)
        chi,H,B=cost(t,psi,l,T)
        assert sign*B>0
        print(t.str(4),n,B.str(18))
    assert physical(12,6)<left<right<physical(8,'2.5')
    A=2*(1+theta)
    u=A/(3+(9+A*(A-1)).sqrt())
    k=(3*A/(4-A)).sqrt()
    psi,l,T=u.acos(),k*(1-u/3).acos(),(R(2)/3).acos()
    chi,H,B=cost(theta,psi,l,T)
    assert H.overlaps((R(5)/6).sqrt()) and B.contains(0)
    assert R('2.630')<chi/SIGMA<R('2.632')
    print('u, l, T, H, chi/sigma')
    print(*(q.str(16) for q in [u,l,T,H,chi/SIGMA]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check()
