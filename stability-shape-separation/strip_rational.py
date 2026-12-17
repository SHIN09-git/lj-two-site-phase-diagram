"""Independent pure-Fraction proof with exact dyadic outward sums."""
from fractions import Fraction as F
from itertools import product

ZERO=(F(0),F(0))
R=12
S=2**40
TAIL3=8*F(10,7)**3/(4*R**4)
TAIL6=8*F(10,7)**6/(10*R**10)


def add(x,y):
    return (x[0]+y[0],x[1]+y[1])


def scale(x,a):
    if a>=0:return (a*x[0],a*x[1])
    return (a*x[1],a*x[0])


def mul(x,y):
    z=[a*b for a,b in product(x,y)]
    return min(z),max(z)


def sq(x):
    L,U=x
    return (min(L*L,U*U) if L*U>0 else F(0),max(L*L,U*U))


def ceil(z):
    return -(-z//1)


def prove(T,H,mode):
    r,s,u,v=mode
    Hf=(1/H[1],1/H[0])
    ne=add((r*r,r*r),scale(Hf,s*s))
    np=add((u*u,u*u),scale(Hf,v*v))
    norm=mul(ne,np)
    ups=[0,0]
    for m in range(R+1):
        for n in range(1 if m==0 else -R,R+1):
            x=add((m,m),scale(T,n))
            P=sq(add(scale(x,u),(v*n,v*n)))
            E=sq(add(scale(x,r),(s*n,s*n)))
            Q=add(sq(x),scale(H,n*n))
            j=1/Q[1],1/Q[0]
            z=mul(P,j)
            h=tuple(q**4 for q in j)
            b=mul(E,mul(h,add(scale(z,8),scale(np,-1))))
            a=mul(E,mul(tuple(q**7 for q in j),add(scale(z,14),scale(np,-1))))
            c=add(a,scale(b,-2))
            ups[0]+=ceil(a[1]*S)
            ups[1]+=ceil(c[1]*S)
    tail=norm[1]*(13*TAIL6+14*TAIL3)/2
    upper=F(max(ups),S)+tail
    return upper < -norm[1]/100


def main():
    T=(F(11,50),F(7,25))
    H=[F(23,25),F(11,10),F(7,5),F(2),F(81,25)]
    dirs=[(0,1,3,-1),(2,-1,0,1),(1,-1,0,1),(1,-3,0,1)]
    for k,mo in enumerate(dirs):
        stack=[(T,(H[k],H[k+1]),0)]
        n=0
        depth=0
        while stack:
            X,Y,d=stack.pop()
            if prove(X,Y,mo):
                n+=1
                depth=max(depth,d)
            else:
                assert d<28
                l,r=X
                a,b=Y
                if r-l>=(b-a)/2:
                    m=(r+l)/2
                    stack.extend([((l,m),Y,d+1),((m,r),Y,d+1)])
                else:
                    c=(a+b)/2
                    stack.extend([(X,(a,c),d+1),(X,(c,b),d+1)])
        print('exact',k+1,'leaves',n,'depth',depth,flush=True)


if __name__=='__main__':
    main()
