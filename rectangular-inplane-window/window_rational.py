"""Independent integer-direction rounding at the aspect switch; scalar inequalities."""
from fractions import Fraction as F
from math import factorial,isqrt

S=10**17


def plus(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]


def mul(a,b):
    v=[i*j for i in a for j in b]
    return min(v),max(v)


def div(a,b):
    assert b[0]*b[1]>0
    return mul(a,(1/b[1],1/b[0]))


def sqrtI(x):
    t=10**18
    a,b=(j*t*t for j in x)
    assert a>0
    return F(isqrt(a.numerator//a.denominator),t),F(isqrt(b.numerator//b.denominator)+1,t)


def sum_for(h,R,u,K):
    a,b=h.numerator,h.denominator
    B=b*b;A=a*a
    Z=[0]*6
    for m in range(R+1):
        for n in range(R+1):
            if m==n==0:continue
            W=(1+(m!=0))*(1+(n!=0))
            M=m*m;N=n*n;Q=B*M+A*N
            C1=K*B*M-Q;C2=K*A*N-Q;C3=K*a*b*m*n
            scale=S*B**u
            vals=[W*M*C1//2,W*N*C1//2,W*M*C2//2,W*N*C2//2,W*m*n*C3,2*W*(m%2)*C2]
            q=Q**(u+1)
            for j,v in enumerate(vals): Z[j]+=v*scale//q
    E1=(K-1)*F(4,(2*u-4)*R**(2*u-4))
    E2=(K-1)*F(16,(2*u-2)*R**(2*u-2))
    return [(F(z,S)-(E2 if j==5 else E1),F(z+(R+1)**2,S)+(E2 if j==5 else E1))
            for j,z in enumerate(Z)]


def root_bracket():
    for i,k in enumerate([10105963,10105966]):
        h=F(k,10**7)
        A=sum_for(h,112,7,14);B=sum_for(h,112,4,8);t=div(A[5],B[5])
        Lx,Tx,Ty,Ly,C=[plus(a,neg(mul(t,b))) for a,b in zip(A[:5],B[:5])]
        G=plus(plus(sqrtI(mul(Lx,Ly)),sqrtI(mul(Tx,Ty))),C)
        assert G[0]>0 if i==0 else G[1]<0
        print('rational switch enclosure',float(h),float(G[0]),float(G[1]))


def scalar():
    E=480;h=F(253,250);phi=F(314,100)
    assert sum((2*phi/h)**j/factorial(j) for j in range(18))>E
    pi=F(22,7)
    assert pi**8/432+64*pi**5/45<510*(1-F(128,E*E))
    assert sum(F(factorial(2+j),factorial(j)*factorial(2-j)*24**j) for j in range(3))<F(4,3)
    assert sum(F(factorial(5+j),factorial(j)*factorial(5-j)*24**j) for j in range(6))<F(10,3)
    R0=F(510,27*E**3)/(1-F(1,E))
    R2=F(510,3*E**3)/(1-F(1,E))
    R4=F(1530,E**3)/(1-F(4,3*E))
    eps=R0+R4;b0=F(48,100000)
    assert eps<F(1,60000) and F(4,8000)-R2>b0
    lam=(35*phi/(128*h)-F(1,2))/(F(1,2)+5*phi/(16*h))
    assert lam>F(2,9)
    Q=1+h*h;R=40
    Z=sum(F((1+(m!=0))*(1+(n!=0)),(m*m+n*n)**2)
          for m in range(R+1) for n in range(R+1) if m or n)+F(4,R*R)
    assert Z<F(151,25)
    gamma=4*(F(147,100)*(8/Q-1)/Q**4-(14*h*h/Q-1)/128)-F(77,200)*(Z-5)
    assert gamma>F(2,5)
    small=F(1,10000); LH=2; LL=F(2,5); TH=F(3,40)
    assert gamma*small>eps
    assert b0*LL>2*small*(2*LH*TH+TH*TH)
    assert (1+TH/LL)**2<2
    print('row defect eps upper',float(eps),'mixed slack lower',float(gamma),'far longitudinal ratio lower',float(lam))


if __name__=='__main__':
    scalar()
    root_bracket()
