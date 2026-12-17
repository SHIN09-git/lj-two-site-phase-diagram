"""Exact audit of an anisotropic zero-average-pressure example."""
from fractions import Fraction as F


def main():
    assert sum(F(3)**k / factorial(k) for k in range(9))>20
    tail=F(3*2**6,8000)/(1-F(3,2)**6/8000)
    assert tail<F(1,40)
    R=52; S=10**16
    a,b=11,10
    totals=[[0]*2 for _ in range(2)]
    for m in range(R+1):
        for n in range(R+1):
            if m==n==0:continue
            N=(m*b)**2+(n*a)**2
            W=(1+(m!=0))*(1+(n!=0))
            for i,c in enumerate((m*m,n*n)):
                for j,u in enumerate((7,4)):
                    totals[i][j]+=W*c*S*b**(2*u)//N**u
    L=[[(F(t,S),F(t+(R+1)**2,S)+F(8,(2*u-4)*R**(2*u-4)))
        for t,u in zip(row,(7,4))] for row in totals]
    L.append([(L[0][j][0]+F(a,b)**2*L[1][j][0],L[0][j][1]+F(a,b)**2*L[1][j][1]) for j in range(2)])
    X,Y,Z=[(row[0][0]/row[1][1],row[0][1]/row[1][0]) for row in L]
    assert Y[1]<Z[0]<Z[1]<X[0]
    print('exact upper thermal variance:',float(tail))
    print('long axis / mean zero pressure / short axis',*((float(q[0]),float(q[1])) for q in (Y,Z,X)))


def factorial(k):
    z=1
    for j in range(2,k+1):z*=j
    return z


if __name__=='__main__':
    main()
