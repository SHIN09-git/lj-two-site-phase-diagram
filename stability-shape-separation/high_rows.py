"""Rational inequalities for the unbounded-height and parameter reductions."""
from fractions import Fraction as F

def main():
    # Q >= (7/10)(m^2+n^2) in all four finite boxes.
    assert 1-F(7,25)>F(7,10)
    assert F(23,25)+F(7,25)**2-F(7,25)>F(7,10)
    assert F(23,25)<1-F(7,25)**2
    pi0,pi1=F(157,50),F(22,7)
    assert 5*pi1/16==F(55,56)
    # The convenient upper bound 55/56 is just 5*(22/7)/16, exactly.
    assert 35*pi0/128>F(6,7)
    assert 3*pi1/8<F(6,5)
    y=F(5,9)
    r=(F(6,7)-y)/(F(55,56)+y)
    assert F(3,4)*(8*r-1)-13*y**6>F(4,100)
    z=lambda s:1+F(1,2**s)+F(2,2**s*(s-1))
    far=2*(13*(y**12*z(12)+F(6,5)*y**11*z(11))
           +F(3,4)*(y**6*z(6)+F(6,5)*y**5*z(5)))
    bound=2*(F(3,4)*z(6)-1)+far
    assert bound<-F(1,4)
    print('large height: vertical longitudinal row coefficient < -0.04'
          ' times a positive row sum if tau >= 3/4')
    print('large height: horizontal transverse quadratic coefficient < -1/8 if tau <= 3/4')

if __name__=='__main__':
    main()
