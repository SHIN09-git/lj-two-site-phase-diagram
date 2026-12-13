"""A posteriori enclosure for the N-row *total* slip-barrier limit.

Standard library, 3.10+.  Run: python -B certify.py
Input: half_profile.txt is just a trial point; its source is not trusted.
All comparisons use integers.  Intervals are closed, denominator 10**78.
For the analytic ingredients and model assumptions see the companion note.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import sys

DIG=78
S=10**DIG
def check(c,label):
    if not c: raise ArithmeticError(label)
def up(n,d): return -((-n)//d)
def rootfloor(n,k):
    if k==2:return isqrt(n)
    a,b=0,1<<((n.bit_length()+k-1)//k)
    while b-a>1:
        c=(a+b)//2
        if c**k<=n: a=c
        else: b=c
    return a

class I:
    __slots__=('l','h')
    def __init__(self,l,h):
        if h<l: raise ArithmeticError("reversed interval")
        self.l=l;self.h=h
    def __add__(self,t):
        if isinstance(t,int):return I(self.l+t*S,self.h+t*S)
        return I(self.l+t.l,self.h+t.h)
    __radd__=__add__
    def __neg__(self): return I(-self.h,-self.l)
    def __sub__(self,t):
        if isinstance(t,int):return self+(-t)
        return I(self.l-t.h,self.h-t.l)
    def __rsub__(self,t): return -self+t
    def __mul__(self,t):
        if isinstance(t,int):
            return I(self.l*t,self.h*t) if t>=0 else I(self.h*t,self.l*t)
        if self.l>=0 and t.l>=0: return I(self.l*t.l//S,up(self.h*t.h,S))
        a=self.l*t.l,self.l*t.h,self.h*t.l,self.h*t.h
        return I(min(a)//S,up(max(a),S))
    __rmul__=__mul__
    def inv(self):
        check(self.l>0,"positive denominator")
        return I(S*S//self.h,up(S*S,self.l))
    def __truediv__(self,t):
        if isinstance(t,int):
            check(t>0,"denominator")
            return I(self.l//t,up(self.h,t))
        return self*t.inv()
    def __rtruediv__(self,t): return self.inv()*t
    def __pow__(self,n):
        check(n>=0,"use inv() first")
        if not n:return ONE
        if n==1:return self
        if n==2 and self.l<=0<=self.h:return I(0,up(max(self.l**2,self.h**2),S))
        ans=self
        for d in bin(n)[3:]:
            ans=ans*ans
            if d=="1": ans=ans*self
        return ans
    def root(self,k):
        check(self.l>=0,"root")
        return I(rootfloor(self.l*S**(k-1),k),rootfloor(self.h*S**(k-1),k)+1)
    def abs_up(self):
        a=max(abs(self.l),abs(self.h))
        return I(a,a)
    def wide(self):
        a=max(abs(self.l),abs(self.h))
        return I(-a,a)
    def within(self,l,h):
        return Q(l).h < self.l <= self.h < Q(h).l
    def show(self,n=30):
        def one(x):
            a,b=divmod(abs(x),10**n)
            return ('-' if x<0 else '')+str(a)+'.'+str(b).zfill(n)
        d=10**(DIG-n)
        return '['+one(self.l//d)+', '+one(up(self.h,d))+']'

def Q(x):
    u=F(x)*S
    return I(u.numerator//u.denominator,up(u.numerator,u.denominator))
ONE=Q(1);ZERO=Q(0)

def atan1(q):
    a=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(66))
    return Q(a)+Q(F(1,133*q**133)).wide()
PI=16*atan1(5)-4*atan1(239)

def expneg(x):
    # x/512 <= 1/2.  Taylor to degree 50 and alternating remainder.
    z=x/512
    check(0<=z.l<=z.h<=S//2,"exp argument")
    v=ONE
    for n in range(50,0,-1):v=ONE-v*z/n
    from math import factorial
    v=v+Q(F(1,2**51*factorial(51))).wide()
    for j in range(9):v=v*v
    return v

# Analytic Euler--Maclaurin remainder <= magnitude of last included term.
P=18
B=[F(1)]
for j in range(1,2*P+1):
    B.append(-sum(comb(j+1,k)*B[k] for k in range(j))/(j+1))
check(B[1]==F(-1,2) and B[2]==F(1,6) and B[4]==F(-1,30),"Bernoulli")
@lru_cache(None)
def em_coeff(s):
    return [Q(B[2*j]*comb(s+2*j-2,2*j-1)/(2*j)) for j in range(1,P+1)]

def zeta(s,t=ONE):
    check(t.l>0 and s>=2,"Hurwitz zeta domain")
    acc=ZERO
    while t.l<64*S:
        acc=acc+(t.inv()**s)
        t=t+1
    z=t.inv()
    v=z**(s-1)
    acc=acc+v/(s-1)+(v*z)/2
    z2=z*z
    for c in em_coeff(s):
        v=v*z2
        r=c*v
        acc=acc+r
    return acc+r.wide()

def lattice(p):
    return 6*zeta(p)*(zeta(p,ONE/3)-zeta(p,2*ONE/3))/3**p

T,U=lattice(3),lattice(6)
a=(U/T).root(6); b=Q(3).root(2)*a/2
Et=T*T/(2*U)                     # magnitude of the reference energy
K=24*Et/(a*a)                     # e''(a0) with bulk height relaxed
check(a.within('.99','.991') and b.within('.857','.858'),"reference")
print('a0      ',a.show(36))
print('b0      ',b.show(36))

def poly(p):
    v=[F(1)]
    for j in range(1,p):
        v=[(v[m] if m<len(v) else F(0))*(1-F(m,2*j-1))
           +(v[m-1]/(2*j-1) if m else F(0)) for m in range(j+1)]
    return v

def make(p):
    s=2*p-1
    c=PI*comb(2*p-2,p-1)*(1 if p==6 else -2)/4**(p-1)/a
    v=poly(p)
    A=[-(m+1)*x for m,x in enumerate(v)]+[F(0)]
    Y=[(m-s)*x for m,x in enumerate(v)]+[F(0)]
    for m,x in enumerate(v):
        A[m+1]+=x; Y[m+1]-=x
    coeff=[v,A,Y]
    check(all(sum(abs(e) for e in row)<1000 for row in coeff),"polynomial")
    check((2*c.abs_up()*(Q(16)/13)**s*2).h <100*S,"prefactor")
    return s,c,[[Q(x) for x in row] for row in coeff]

pieces=[make(p) for p in (3,6)]
def evalpoly(c,x):
    v=c[-1]
    for e in c[-2::-1]:v=v*x+e
    return v

CUT=32
def harmonic(k,Y,odd):
    val=da=dy=ZERO
    for h in range(1,CUT//k+1):
        z=2*PI*h*Y/a
        f=expneg(z)*(-2 if odd and h%2 else 2)
        for s,c,polys in pieces:
            g=f*c*Y.inv()**s
            val=val+g*evalpoly(polys[0],z)
            da=da+g*evalpoly(polys[1],z)
            dy=dy+g*evalpoly(polys[2],z)
    return val,da/a,dy/Y

def dc(r,d,ends):
    # Returns exact DC enclosure summed over all arcs with a given intersection.
    # ends = 0,1,2 according to how many support endpoints are reached.
    if not ends:
        u=(r*b+d).inv()
        v=u**5; w=v*v*u
        c=pieces[0][1]*v; e=pieces[1][1]*w
        return c+e,(-5*c-11*e)*u
    t=r+d/b
    def term(s):
        w=zeta(s,t)
        if ends==2: w=zeta(s-1,t)+(1-t)*w
        return b.inv()**s*w
    E=G=ZERO
    for s,c,_ in pieces:
        E=E+c*term(s)
        G=G-s*c*term(s+1)
    return E,G

@lru_cache(None)
def base_dc(r,ends): return dc(r,ZERO,ends)
@lru_cache(None)
def base_harm(k): return harmonic(k,k*b,k%2)

def certificate(z):
    m=len(z)-1
    check(8<=m<=1024,"support")
    check((b+z[0]).within('15/16','65/64'),"core")
    check(all(x.l>=0 and (b+x).within('13/16','29/32') for x in z[1:]),"regular")
    check(z[0].l>0,"nonnegative trial")
    v=z[:0:-1]+z
    n=2*m+1
    pref=[ZERO]
    for x in v:pref.append(pref[-1]+x)
    W=DA=ZERO
    diff=[ZERO]*(n+1)
    def add(i,j,g):
        diff[i]=diff[i]+g
        diff[j+1]=diff[j+1]-g

    # Zero frequency: exact interval-intersection grouping; reflect the arcs.
    for i in range(m+1):
        for j in range(i,n-i):
            r=j+1-i; d=pref[j+1]-pref[i]
            ends=int(i==0)+int(j==n-1)
            e,g=dc(r,d,ends)
            f,h=base_dc(r,ends)
            W=W+(e-f)
            add(i,j,g-h)
            if i+j!=n-1:
                W=W+(e-f)
                add(n-1-j,n-1-i,g-h)
    DA=-W/a

    # Harmonics: sum q=k*l <=32.  Min/max restrict arcs to the finite support.
    for k in range(1,CUT+1):
        E,A,G=base_harm(k)
        for i in range(1-k,(n-k)//2+1):
            j=i+k-1
            l=max(i,0); h=min(j,n-1)
            d=pref[h+1]-pref[l]
            odd=(k-int(l<=m<=h))%2
            e,p,g=harmonic(k,k*b+d,odd)
            W=W+(e-E);DA=DA+(p-A)
            add(l,h,g-G)
            if i+j!=n-1:
                W=W+(e-E);DA=DA+(p-A)
                add(n-1-h,n-1-l,g-G)
    # Each Fourier tail for all starts (including both defect/reference terms)
    # is bounded, also in the l1 norm of its entire vertical derivative vector.
    j=CUT+1
    c=2*10**6*(2*m+j)*j*j*(5*j)**7*expneg(Q(5*j))
    ratio=(Q(j+1)/j)**10*expneg(Q(5))
    check(ratio.h<S and (c/(1-ratio)).h<Q('1e-36').l,"Fourier remainder")
    rem=Q('1e-36')
    W=W+rem.wide();DA=DA+rem.wide()
    G1=G2=curr=ZERO
    for q in diff[:-1]:
        curr=curr+q; G1=G1+curr.abs_up();G2=G2+curr**2
    # DC part of exterior force: 240 k^-7 curvature at Y>=k b and k>=2.
    c1=30*pieces[0][1].abs_up()/b**7
    c2=132*pieces[1][1].abs_up()/b**13/2**6
    check(c1.h+c2.h<240*S,"DC curvature")
    h1=h2=ZERO
    for j,t in enumerate(v):
        d=Q(n-j)
        h1=h1+t*(d.inv()**5+d.inv()**4/4)
        h2=h2+t*(d.inv()**10+d.inv()**9/9).root(2)
    ext1=16*h1;ext2=8*Q(2).root(2)*h2
    g1=G1+ext1+rem
    g2=(G2+ext2**2).root(2)+rem
    correction=g2**2/32
    C=I(W.l-correction.h,W.h)
    # A posteriori l1 bound on the minimizer error; strain estimates.
    err=g1/16
    Z=pref[-1]+err.wide()
    tau=DA+(1024*err).wide()
    alpha=tau**2/(2*K)
    gamma=3*PI*zeta(5)*Z**2/(4*a*b**7)
    print('M       ',m)
    print('trial   ',W.show(35))
    print('trial da',DA.show(20))
    if m==8:
        check(DA.within('1.29','1.30') and g1.h<Q('.00012').l,'short seed')
        check(pref[-1].h<Q('.18').l,'short support l1 size')
    print('g_in^2  ',G2.show(42))
    print('||g||2 <=',g2.show(30).split(', ')[1][:-1])
    print('||g||1 <=',g1.show(30).split(', ')[1][:-1])
    print('error <=',correction.show(35).split(', ')[1][:-1])
    print('C_inf   ',C.show(31))
    print('Z       ',Z.show(17))
    print('tau     ',tau.show(17))
    print('K       ',K.show(17))
    print('alpha   ',alpha.show(17))
    print('tau/K   ',(tau/K).show(17))
    print('gamma   ',gamma.show(17))
    print('y0      ',(b+z[0]+(g2/16).wide()).show(19))
    if m==320:
        check(C.within('.73811513408689812519662561','.73811513408689812519662582'),'reported limit')
        check(alpha.within('.01013509882','.01013509892'),'reported slope')
        check(gamma.within('.10690000222','.10690000224'),'reported image term')
        check(tau.within('1.295415863','1.295415871'),'stress')
        check(Z.within('.12154770804','.12154770805'),'dilation')
    return C,alpha,tau,gamma

if __name__=="__main__":
    rows=Path(__file__).with_name('half_profile.txt').read_text(encoding='ascii').split()
    if len(sys.argv)>1:rows=rows[:1+int(sys.argv[1])]
    certificate([Q(v) for v in rows])
