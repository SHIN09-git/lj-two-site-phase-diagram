"""One isolated centered episode, with rigorous outward angular bounds."""
from fractions import Fraction as F
from math import isqrt
from support import S, I, iv, check, determinant
from cutoff import mirror_input, repeated, mat, cf_interval

def root(y):
    check(y.l>0)
    return I(isqrt(y.l*S),isqrt(y.h*S)+1)

def box(a,b):
    return I(iv(a).l,iv(b).h)

def setup():
    w=repeated(*mirror_input(13),260)
    check(w[42:45]==(18,1,8))
    x=box(*cf_interval(w[43:]))
    p,u,q,v=M=mat(w[:43])
    r=(p*x+u)/(q*x+v)
    beta=(v*r+u)/(q*r+p)
    P=1+1/(x-1)
    Q=1+1/beta
    check(P.lo()>9 and P.hi()<10 and Q.lo()>19 and Q.hi()<20)
    return P,Q,r,M

def xy(H,P,Q):
    B=Q+1/P
    C=H*H+Q/P
    X=2*C/(B+root(B*B-4*C))
    check(0<X.l and 2*X.h<S and H.lo()>1)
    return X,H

def sine(h,P,Q,r,M):
    X,H=xy(h,P,Q)
    p,u,q,v=M
    # sorted third-edge coordinate w=1-1/z; z=1/(1-w)
    s=(1-X)**2+H*H
    a,b=(1-X)/s,H/s
    check(0<a.l and a.h<S and (a*a+b*b-a).l>0)
    return b/(((q*a+v)**2+(q*b)**2)*r)

def angles(hs):
    P,Q,r,M=setup()
    for j,h in enumerate(hs):
        X,H=xy(iv(h),P,Q)
        d=determinant(H,X)[0]
        check((-d if j in (0,3) else d).l>0,"endpoint determinant sign")
    out=[]
    for a,b in [hs[:2],hs[2:]]:
        s=sine(box(a,b),P,Q,r,M)
        check(s.l>0 and s.h<S//10)
        # angle lies between sin(theta) and tan(theta) <= s/(1-s^2).
        out.append((s.lo(),s.hi()/(1-s.hi()**2)))
    return out

def run():
    center=[158517511101181606197436216460637108602,
            158517511101181606197439523136756015186]
    hs=[F(c+d,10**38) for c in center for d in (0,1)]
    A,B=angles(hs)
    low=(72636119748979362963809772987193254,
         72636119748979362963811308009468978)
    for name,(u,v),z in zip(("exit","entry"),(A,B),low):
        check(z<u*10**80<=v*10**80<z+1)
        print(name,":",z,"< 10^80 * theta(rad) <",z+1)
    w1,w2=B[0]-A[1],B[1]-A[0]
    check(1535022275724<w1*10**80<w2*10**80<1535022275725)
    print("width: 1535022275724 < 10^80 * Delta theta(rad) < 1535022275725")
    a,b=[cf_interval(repeated(*mirror_input(x),230)) for x in (12,13)]
    check(F("7.39259e-91")<b[0]-a[1]<b[1]-a[0]<F("7.39260e-91"))
    check(F("3.92810187674274728698")<a[0]<b[1]<F("3.92810187674274728699"))
    print("ratio gap: 7.39259e-91 < R_13 - R_12 < 7.39260e-91")
    print("The word and uniqueness checks are in verify.py, not inferred by sampling.")

if __name__=="__main__":
    run()
