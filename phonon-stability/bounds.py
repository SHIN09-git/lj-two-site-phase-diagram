"""Integer-denominator enclosure of triangular lattice moments."""
from fractions import Fraction as F
from collections import defaultdict


def sector_sums(R):
    C = defaultdict(int)
    M = defaultdict(int)
    for m in range(-R, R+1):
        for n in range(max(-R, m-R), min(R, m+R)+1):
            if m == n == 0:
                continue
            Q = m*m-m*n+n*n
            assert 4*Q >= 3*max(abs(m), abs(n), abs(m-n))**2
            x=2*m-n
            c=x**6-45*x**4*n*n+135*x*x*n**4-27*n**6
            assert abs(c) <= 64*Q**3
            C[Q] += 1
            M[Q] += c
    assert sum(C.values()) == 3*R*(R+1)
    assert C[1] == C[3] == 6 and C[2] == 0
    return C,M


def sums(R, exponents=(2,3,5,6)):
    C,M = sector_sums(R)
    out = {}
    for s in exponents:
        zs = sum(F(n,Q**s) for Q,n in C.items())
        ms = sum(F(n,64*Q**(s+3)) for Q,n in M.items())
        t = 6*F(4,3)**s*F(1,(2*s-2)*R**(2*s-2))
        out[s] = (zs,zs+t,ms-t,ms+t)
    return out


def fmt(a,b,dig=8):
    t=10**dig
    return (a*t//1, -(-b*t//1))


if __name__ == "__main__":
    u=sums(48)
    for s, (a,b,c,d) in u.items():
        print(s,fmt(a,b),fmt(c,d))
    alpha,beta = u[6][0]/u[3][1],u[6][1]/u[3][0]
    l,h = F(19,10)*alpha,F(19,10)*beta
    assert F(7,4) < l < h < F(19,10)
    assert fmt(l,h) == (179091252,179091272)
    relative = F(19,10)
    assert F(11129,10000)**6 < relative < F(11130,10000)**6
    assert F(1101993,10**6)**6 < l < h < F(1101994,10**6)**6
    A = F(1,24)*(F(17,8)*l*u[2][0]-4*u[5][1])
    B = F(1,24)*(F(17,8)*h*u[2][1]-4*u[5][0])
    C = F(1,24)*(l*u[2][2]/4-F(7,16)*u[5][3])
    D = F(1,24)*(h*u[2][3]/4-F(7,16)*u[5][2])
    assert fmt(A,B) == (21722164,21758884)
    assert fmt(C,D) == (-353945,-345307)
    print("a*^6",fmt(alpha,beta),"a_c^6",fmt(l,h))
    print("quartic coefficients constant & cos6",fmt(A,B),fmt(C,D))
    print("a*",float(alpha)**(1/6),float(beta)**(1/6),"a_c",float(l)**(1/6),float(h)**(1/6))
