"""Finite input -> checked angular cutoff. Python standard library, offline.

Examples:
  python -B cutoff.py --demo
  python -B cutoff.py --prefix 2 3 --period 6 1 12 1
  python -B cutoff.py --ratio 3/2
The first ordinary digit is the integer part. Prefix length may be zero.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import cache
from pathlib import Path
from hashlib import sha256
import argparse
from verify import ALPH, REFERENCE, LOW, HIGH, W, check, clean, expand, periodic_hits, reconstruct

@cache
def rules():
    f=Path(__file__).with_name("angle_rules.csv")
    if not f.exists():
        return reconstruct()[0]
    raw=f.read_bytes()
    check(sha256(raw).hexdigest()==REFERENCE,"unrecognized local rule table")
    rows=raw.decode("ascii").splitlines()
    out={}
    for row in rows[1:]:
        tag,chars=row.split(",")
        w=tuple(map(int,chars.split()))
        out[w]=out[w[::-1]]=tag
    check(len(out)==15449)
    return out

def mat(digits):
    p,u,q,v=1,0,0,1
    for a in digits:
        check(type(a) is int and a>=1, "digits must be positive")
        p,u,q,v=a*p+u,p,a*q+v,q
    check(abs(p*v-q*u)==1)
    return p,u,q,v

def half2(M,x):
    """tan^2(theta_entry/2), x positive rational complete quotient >1."""
    p,u,q,v=M
    check(x>=1 and p>0 and q>0 and p>=u>=0 and q>=v>=0)
    B=p*v+q*u
    return Q(x)/((2*p*q*x+B)*(B*x+2*u*v))

def cf_interval(digits):
    """All complete quotients with given leading digits; unknown residual tail >1."""
    p,u,q,v=mat(digits)
    return tuple(sorted((Q(p,q),Q(p+u,q+v))))

def scale10(k):
    return Q(10)**k

def sqrt_down(a,n=20):
    """Positive rational a -> decimal floor of sqrt(a) with n significant digits."""
    a=Q(a)
    check(a>0 and n>=2)
    e=(a.numerator.bit_length()-a.denominator.bit_length())*30103//200000
    while a<scale10(2*e): e-=1
    while a>=scale10(2*e+2): e+=1
    g=scale10(e+1-n)
    z=a/(g*g)
    k=isqrt(z.numerator//z.denominator)
    check((k*g)**2<=a<((k+1)*g)**2)
    return k*g,g,e,k

def dec_down(a,n=20):
    _,_,e,k=sqrt_down(a,n)
    x=str(k)
    return x[0]+"."+x[1:]+"e"+str(e)

def safe_rad(a,n=20):
    """If tan²(theta/2)>=a, 0<a<=1, then theta>sin(2 atan sqrt(a))."""
    check(0<a<=1)
    return dec_down(4*a/(1+a)**2,n)

def repeated(prefix,cycle,n):
    return (prefix+cycle*(1+max(0,n-len(prefix))//len(cycle)))[:n]

def is_all_angle(w,start,bans):
    # start=0 or 2 means all big letters from ordinary index 2 on are legal.
    if not (3<=w[0]<=13 and w[1]==1 and start in (0,2)):
        return False
    ray=w[2:88:2]
    check(len(ray)==43)
    return clean(ray[::-1]+(2*w[0],)+ray,bans)

def analyze(prefix,cycle,n=20):
    p,c=tuple(prefix),tuple(cycle)
    if p and p[0]==0:  # reciprocal: remove the zero integer part
        p=p[1:]
    if not c or any(type(a) is not int or a<1 for a in p+c):
        raise ValueError("positive digits required, except initial zero of a nonempty prefix")
    if any((a==1)==(b==1) or (a!=1 and a not in ALPH) for a,b in zip(c,c[1:]+c[:1])):
        return {"class":"recurrent","reason":"alphabet/alternation"}
    bans=rules()
    blocked=periodic_hits(tuple(x for x in c if x!=1),bans)
    if blocked:
        return {"class":"recurrent","reason":blocked[0]}
    start=len(p)+(1 if c[0]==1 else 0)
    w=repeated(p,c,start+max(92,2*n+70))
    check(w[start] in ALPH and w[start+1]==1)
    # Extend the certified legal tail to the left as far as the input permits.
    while start>=2 and w[start-1]==1 and w[start-2] in ALPH:
        i=start-2
        if any(w[i:i+2*k:2] in bans for k in range(2,45,2)):
            break
        start=i
    w=w[:start+max(92,2*n+70)]
    j=start+44
    x,y=cf_interval(w[j:])
    check(w[j]+LOW<=x<=y<=w[j]+HIGH)
    M=mat(w[:j])
    bot,top=half2(M,y),half2(M,x)
    check(0<bot<=top<1)
    return dict({"class":"eventual"},start=start,entry=j,matrix=M,
                ordinary=w[:j+1],lo=bot,hi=top,all_angle=is_all_angle(w,start,bans),
                safe_radians=safe_rad(bot,n),coarse_radians=safe_rad(half2(M,w[j]+HIGH),n))

def rational(r,n=20):
    if r<=0: raise ValueError("positive ratio required")
    p,q=r.numerator,r.denominator
    # H_*<2.14. The upper bound uses arctan z <= z.
    bot=Q(25,107*p*q)**2
    a=pow(Q(4,p*q),2)/3
    y,h,_,_=sqrt_down(a,n)
    return safe_rad(bot,n),y+h

def display(name,p,c,n=20):
    z=analyze(p,c,n)
    print(name)
    if z["class"]=="recurrent":
        print("  RECURRENT. No positive cutoff.",z["reason"])
        return
    print("  EVENTUALLY TWO; all angles through pi/2:",z["all_angle"])
    if z["all_angle"]:
        print("  Two shifts throughout 0 < theta <= pi/2.")
        return
    print("  First legal large digit at d_%d; certified entrance d_%d."%(z["start"],z["entry"]))
    print("  Two shifts for 0 < theta <=",z["safe_radians"],"radians.")
    print("  Using just the entrance digit and earlier digits:",z["coarse_radians"],"radians.")

def mirror_input(a):
    return (3,1)+expand(W[::-1]+(a,)),(6,1)

def demo():
    for a in (12,13):
        p,c=mirror_input(a)
        display("Mirror witness c="+str(a),p,c)
        check(analyze(p,c)["all_angle"]==(a==12))
    display("Pure cycle (12, W, 6) with separators",(),expand((12,)+W+(6,)))
    display("Prefix [100,1], then cycle (13, W, 5)",(100,1),expand((13,)+W+(5,)))
    display("No-switch control",(),(6,1))
    display("Prefix [2,3], then cycle (6,1,12,1)",(2,3),(6,1,12,1))
    display("Recurrent control",(),(14,1))
    r=Q(3,2)
    print("Rational 3/2: safe radians <=",rational(r)[0])
    check(analyze((0,2,3),(6,1,12,1))==analyze((2,3),(6,1,12,1)))
    check(analyze((2,3,6),(1,12,1,6))==analyze((2,3),(6,1,12,1)))
    check(analyze((),(14,1))["class"]=="recurrent")
    check(analyze((),(6,1))["all_angle"])
    check(analyze((1,),(6,1))["all_angle"] is False)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix",nargs="*",type=int,default=[])
    r=parser.add_mutually_exclusive_group(required=True)
    r.add_argument("--ratio",type=Q)
    r.add_argument("--period",nargs="+",type=int)
    r.add_argument("--demo",action="store_true")
    args=parser.parse_args()
    if args.prefix and not args.period:parser.error("--prefix requires --period")
    if args.demo:demo()
    elif args.ratio is not None:print("Rational; two shifts for 0 < theta <=",rational(args.ratio)[0],"radians.")
    else:display("Periodic input",args.prefix,args.period)

if __name__=="__main__":
    main()
