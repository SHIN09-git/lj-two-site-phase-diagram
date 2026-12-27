"""Continuous coverage of a compact interval of wall couplings."""
import csv
from pathlib import Path
from time import perf_counter
from flint import ctx,arb as R
from gate import params, sieve, regular, PI, Wide

def box(u,v):
    return u.lower().union(v.upper())

def refine(r,x,y):
    # Two interval linear combinations, each with one off-diagonal midpoint zero.
    try:
        f,j,T,h,m,det,B=regular(r,x,y)
        if not f.v.contains(0) or not j.v.contains(0) or T.v<0 or h.v<0:
            return None
        x0,y0,r0=x.mid(),y.mid(),r.mid()
        F,J,T0=regular(r0,x0,y0)[:3]
        a,b,c,d=f.a.mid(),f.b.mid(),j.a.mid(),j.b.mid()
        def shrink(p,q,u,v,idx):
            val=p*F.v+q*J.v+(p*f.c+q*j.c)*(r-r0)
            if idx==0:
                t,w,u0,v0=p*f.a+q*j.a,p*f.b+q*j.b,x0,y0
            else:
                t,w,u0,v0=p*f.b+q*j.b,p*f.a+q*j.a,y0,x0
            rem=val+w*(v-v0)
            if not (rem+t*(u-u0)).contains(0):
                return None
            if t.contains(0):
                return u
            try:
                return u.intersection(u0-rem/t)
            except ValueError as error:
                if str(error)=='empty intersection':
                    return None
                raise
        for _ in range(2):
            x=shrink(d,-b,x,y,0)
            if x is None:
                return None
            y=shrink(-c,a,y,x,1)
            if y is None:
                return None
        if T0.v+T.a*(x-x0)+T.b*(y-y0)+T.c*(r-r0)<0:
            return None
        return x,y
    except Wide:
        return x,y

def hull(hits):
    x,y=hits[0]
    for u,v in hits[1:]:
        x,y=x.union(u),y.union(v)
    return x,y

def split(z):
    return z.lower().union(z.mid()),z.mid().union(z.upper())

def cover(r,cells,tol,stats):
    pr=params(r)
    out=[]
    stack=cells.copy()
    while stack:
        x,y=stack.pop()
        stats[0]+=1
        if not sieve(pr,x,y):
            continue
        size=max(float(x.rad()),float(y.rad()))
        if size>tol:
            if x.rad()>y.rad():
                stack.extend((z,y) for z in split(x))
            else:
                stack.extend((x,z) for z in split(y))
            continue
        if size<=.026:
            stats[1]+=1
            cell=refine(r,x,y)
            if cell is not None:
                out.append(cell)
        else:
            out.append((x,y))
    return out


def gluing():
    from same_sum import shoot
    ctx.prec=240
    left,right=R('.13292676456115458284'),R('.13292676456115458285')
    assert shoot(left)['x']<R('.5')<shoot(right)['x']
    t=left.union(right)
    r=(2*(1-t)/3).sqrt()
    l=2*((3*(1+t)/(1-t)+3).sqrt()/2).atan()
    x=PI/2
    f,j,T,h,m,det,B=regular(r,x,l)
    assert f.v.contains(0) and j.v.contains(0) and T.v.contains(0)
    assert h.v.overlaps(l) and m.v.contains(1) and B.v.contains(1)
    assert R('.76029')<r<R('.7603')
    return r,x,l


def compare(r,x,y,glue):
    # Include the zero-time solution at the critical parameter.
    re,xe,ye=glue
    f,j,T,h,m,det,B=regular(r.union(re),x.union(xe),y.union(ye))
    if not det<0:
        return False
    dx=(f.b*j.c-j.b*f.c)/det
    dy=(j.a*f.c-f.a*j.c)/det
    return T.c+T.a*dx+T.b*dy<0


def certify_range(lo,hi,glue):
    ctx.prec=96
    first=R(0).union(PI)
    stats=[0,0,0,0,0]
    stack=[(R(lo),R(hi),[(first,first)],0)]
    while stack:
        a,b,cells,n=stack.pop()
        assert a<b
        r=box(a,b)
        # Floating point controls traversal only. No exclusion relies on it.
        tol=min(.125,max(.00001,float(r.rad())*4))
        hits=cover(r,cells,tol,stats)
        if not hits:
            assert r>glue[0]
            stats[2]+=1
            continue
        x,y=hull(hits)
        if max(x.rad(),y.rad())<.06:
            try:
                det=regular(r,x,y)[5]
                if det<0:
                    for _ in range(3):
                        new=refine(r,x,y)
                        if new is None:
                            break
                        x,y=new
                    if new is None:
                        assert r>glue[0]
                        stats[2]+=1
                        continue
                    hits=[(x,y)]
                    det=regular(r,x,y)[5]
                    if det<0 and r<glue[0]:
                        stats[3]+=1
                        continue
                    if det<0 and r>R('.76025') and r<R('.76035') and compare(r,x,y,glue):
                        stats[4]+=1
                        continue
            except Wide:
                pass
        assert n<24,(r,len(hits),x,y)
        mid=r.mid()
        assert a<mid<b
        stack.extend(((mid,b,hits,n+1),(a,mid,hits,n+1)))
    print(lo,hi,stats,flush=True)
    return [lo,hi,*stats]


def main():
    start=perf_counter()
    glue=gluing()
    bounds=['.0078125','.01','.015','.02','.03','.05','.1','.2','.3',
            '.4','.5','.6','.65','.7','.735','.755','.76','.76029','.7603','.77','.8','.817']
    assert R(bounds[0])==R(1)/128 and R(bounds[-1])>(R(2)/3).sqrt()
    rows=[]
    for lo,hi in reversed(list(zip(bounds,bounds[1:]))):
        rows.append(certify_range(lo,hi,glue))
    with Path(__file__).with_name("compact.csv").open("w",encoding="ascii",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(["r_low","r_high","sieve","mean_value","empty","unique","threshold_comparison"])
        writer.writerows(rows[::-1])
    print("Total counts",*[sum(row[k] for row in rows) for k in range(2,7)])
    print("Seconds",round(perf_counter()-start,2))

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
