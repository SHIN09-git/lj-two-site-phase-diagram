"""Squared-radius rational enclosures for the full square-lattice witness."""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial


class IV:
    def __init__(self,a,b=None):
        self.a=F(a)
        self.b=self.a if b is None else F(b)
        assert self.a<=self.b
    def __add__(self,other):
        w=other if isinstance(other,IV) else IV(other)
        return IV(self.a+w.a,self.b+w.b)
    def __neg__(self):
        return IV(-self.b,-self.a)
    def __sub__(self,other):
        return self+-other
    def __mul__(self,other):
        w=other if isinstance(other,IV) else IV(other)
        v=[a*b for a in (self.a,self.b) for b in (w.a,w.b)]
        return IV(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,other):
        w=other if isinstance(other,IV) else IV(other)
        assert w.a*w.b>0
        return self*IV(1/w.b,1/w.a)
    def show(self,d=9):
        scale=10**d
        return (self.a*scale//1,-(-self.b*scale//1))


def tail(R,p):
    return F(8,(2*p-2)*R**(2*p-2))


def square(R):
    # Collect moments commensurate with the exact square symmetry.
    agg=defaultdict(lambda:[0]*6)
    for m in range(-R,R+1):
        for n in range(-R,R+1):
            Q=m*m+n*n
            if not Q:
                continue
            row=agg[Q]
            row[0]+=1
            row[1]+=m*m
            row[2]+=m**4
            row[3]+=m*m*n*n
            if m%2:
                row[4]+=1
                row[5]+=n*n
    assert sum(row[0] for row in agg.values())==4*R*(R+1)
    out=[]
    for p,M in [(7,14),(4,8)]:
        S=[F(0)]*4
        for Q,(_,u,v,w,odd,odd_y2) in agg.items():
            den=Q**(p+1)
            S[0]+=F(M*v-u*Q,2*den)
            S[1]+=F(M*w-u*Q,2*den)
            S[2]+=F(M*w,den)
            S[3]+=F(2*(M*odd_y2-odd*Q),den)
        err=[F(M-1,2)*tail(R,p-1)]*3+[2*(M-1)*tail(R,p)]
        out.append(tuple(IV(s-e,s+e) for s,e in zip(S,err)))
    return out


def row(n,R=32):
    z=[]
    for p,M in [(7,14),(4,8)]:
        total=sum(F(M*m*m-(m*m+n*n),(m*m+n*n)**(p+1)) for m in range(-R,R+1))
        rem=F(2*(M-1),(2*p-1)*R**(2*p-1))
        z.append(IV(total-rem,total+rem))
    return z


def full_band(tx,tu,Al,At,Ac,Bl,Bt,Bc):
    # Poisson constants. All estimates use pi in (157/50,22/7).
    p=F(22,7)
    xx=F(1,500)
    assert sum(F(157,25)**j/factorial(j) for j in range(16))>500
    assert 1+F(6,24)+F(12,24**2)<F(4,3)
    assert sum(F(factorial(5+j),factorial(j)*factorial(5-j)*24**j)
               for j in range(6))<F(10,3)
    assert (2*p*p/3)*(p**6/960*F(10,3)+F(32,15)*p**3)<500
    assert F(500)/(1-128*xx*xx)<510
    rem2=170*xx**3/(1-xx)
    rem4=510*xx**3*(3-2*xx)/(1-xx)**2
    ax,bx=row(2)
    a2=ax-bx*tx
    a,b=row(1)
    a1=a-b*tu
    b0=4*a2-IV(0,rem2)
    b1=a1-IV(0,rem4)
    assert b0.a > F(1,3000) and b1.a>F(1,100)
    L0=Al-Bl*tx
    C0=Ac-Bc*tx
    assert C0.b<0 and (L0+b0+C0).a>F(1,4)
    Z=sum(F(1,(m*m+n*n)**2)for m in range(-30,31) for n in range(-30,31) if m or n)+tail(30,2)
    assert Z<F(61,10)
    rho=(tx.a*F(3,4)-F(3,16))-tu.b*(Z-5)/4
    assert rho>F(1,2)
    assert F(13,64)<F(7,9)*tx.a
    print("lower transverse multiplier x 10^9",b0.show())
    print("upper axis remainder x 10^9",b1.show())
    print("mixed lower bound x 10^9",IV(rho).show())


def main():
    q=F(2987,2000)
    (Al,At,Ac,Ax),(Bl,Bt,Bc,Bx)=square(72)
    assert Bt.b<0 and (Bl+Bt+Bc).a>0 and Bx.b<0
    tl=At/Bt
    tu=(Al+At+Ac)/(Bl+Bt+Bc)
    tx=Ax/Bx
    assert F(14932,10000)<tl.a<tl.b<q<tx.a<tx.b<F(14945,10000)
    assert F(15314,10000)<tu.a<tu.b<F(15317,10000)
    assert tx.b<tu.a
    for u in (tl,tu):
        assert (Al-Bl*u).a>1 and (Ac-Bc*u).b<0
    L,T,C,P=[x-y*q for x,y in zip((Al,At,Ac,Ax),(Bl,Bt,Bc,Bx))]
    assert min(L.a,T.a,(L+T+C).a/2)>F(1,10000)
    assert C.b<0 and P.b<-F(1,600)
    full_band(tx,tu,Al,At,Ac,Bl,Bt,Bc)
    for label,v in [('acoustic low',tl),('acoustic up',tu),('X zero',tx),
                    ('gap Tx-Ta',tx-tl),('L at witness',L),('T at witness',T),
                    ('C at witness',C),('X transverse at witness',P)]:
        print(label,'x 10^9 outward',v.show())


if __name__=='__main__':
    main()
