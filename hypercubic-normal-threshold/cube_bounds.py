"""Rational derivative checks of the theta product comparison."""
from fractions import Fraction as F
from math import prod
from random import Random


def test_products():
    rng=Random(20261218)
    count=0
    for d in range(1,8):
        for _ in range(256):
            s=[F(rng.randrange(15),14) for i in range(d)]
            if sum(s) in (0,d): continue
            a=[F(rng.randrange(1,24),24) for i in range(rng.randrange(2,8))]
            A=prod(1-y*z for y in a for z in s)
            B=prod(1-y for y in a)**d
            for y in a:
                dl=sum(z/(1-y*z) for z in s)
                # Derivative of (1-A)/(1-B) with respect to the selected group variable.
                D=A*dl*(1-B)-(1-A)*B*d/(1-y)
                assert D>0
                assert A*dl*sum(a) < 1-A
                count+=1
    print(count,'exact strict finite-product derivative checks')


def square_s(R,s):
    v=sum(F(1,(m*m+n*n)**s)for m in range(-R,R+1)for n in range(-R,R+1)if m or n)
    return v,v+F(8,(2*s-2)*R**(2*s-2))


def main():
    test_products()
    a,b=square_s(28,7)
    c,d=square_s(28,4)
    lo=(1-F(1,2**7))*a/((1-F(1,2**4))*d)
    hi=(1-F(1,2**7))*b/((1-F(1,2**4))*c)
    assert F(99,100)<lo<hi<1
    S=10**9
    print('square normal threshold x 10^9 outward',lo*S//1,-(-hi*S//1))


if __name__=='__main__':
    main()
