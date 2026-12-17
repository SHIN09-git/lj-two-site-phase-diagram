"""Rational switch-point and slope certificate, planar rectangular 12--6."""
from fractions import Fraction as F
from functools import cache

S=10**17


@cache
def sums(h,R):
    a,b=h.numerator,h.denominator
    bsq=b*b
    vals=[[] for _ in range(3)]
    A=[[0]*4 for _ in range(3)]
    for m in range(R+1):
        for n in range(R+1):
            if not (m or n): continue
            W=(1+(m!=0))*(1+(n!=0))
            N=m*m*bsq+n*n*a*a
            v=[(W*S*bsq**p)//(N**p) for p in (7,4)]
            v.extend((W*S*n*n*bsq**p)//(N**p) for p in (8,5))
            for i,bit in enumerate((m%2,n%2,(m+n)%2)):
                if bit:
                    for j in range(4): A[i][j]+=v[j]
    for i in range(3):
        for j in range(4):
            p=(7,4)[j%2]
            z=F(A[i][j],S)
            E=F((R+1)**2,S)+F(8,(2*p-2)*R**(2*p-2))
            vals[i].append((z,z+E))
    return vals


def md(h,R):
    # Each row is the 1/2 D_u value with just a parity indicator.
    return [(u[0]/v[1],u[1]/v[0]) for u,v,a,b in sums(h,R)]


def slope(h,k,R,i):
    # Moments decrease coordinatewise. Bounds for -2h times
    # 7 U_7/D_4 - 4 D_7 U_4 / D_4^2 over h <= x <= k.
    D,D0,U,V=sums(h,R)[i]
    E,E0,W,X=sums(k,R)[i]
    a=7*W[0]/D0[1]-4*D[1]*V[1]/E0[0]**2
    b=7*U[1]/E0[0]-4*E[0]*X[0]/D0[1]**2
    z=[-2*y*t for y in (h,k) for t in (a,b)]
    return min(z),max(z)


def main():
    l,h=F(1038109887,10**9),F(1038109888,10**9)
    A,B=md(l,84),md(h,84)
    assert A[2][0]>A[0][1] and B[0][0]>B[2][1]
    a,b=slope(l,h,64,0);c,d=slope(l,h,64,2)
    assert F(29,100)<a<b<F(30,100) and F(-159,100)<c<d<F(-158,100)
    g=min(A[0][0],B[0][0]);G=max(A[0][1],B[0][1])
    assert F(91131543,10**8)<g<G<F(91131545,10**8)
    print('switch bracket',float(l),float(h),'threshold bracket',float(g),float(G))
    print('X and M slopes at switch in',float(a),float(b),float(c),float(d))
    ub=[]
    for i in range(12):
        x=1+(h-1)*i/12;y=1+(h-1)*(i+1)/12
        lo,hi=slope(x,y,48,2)
        assert hi<F(-1)
        ub.append(hi)
    print('from 1 to the switch, certified M slope upper',float(max(ub)))


if __name__=='__main__':
    main()
