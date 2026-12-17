from fractions import Fraction as F
# R=6h^2, r_av^2=2h^2/3, so R=9 r_av^2.
assert F(6)/F(2,3)==9
# 18r_av derivative of R and radial mass 36 B R.
assert 18**2*F(2,3)==216
# -9 C R^2 angular mass; radial relaxation prefactor.
assert 9*6**2==324 and F(9**2)*F(2,3)/216==F(1,4)
for i in range(1,12):
    for j in range(1,17):
        # q=5/2 example with square-parameters to keep arithmetic exact.
        hh=F(i,13); kk=F(j,19)
        h,k=hh**2,kk**2
        assert h*h*k**4/(h**4+k*k) <= h*kk**5
        assert k*(h*h+k)/(h*h+k*k)<=1+k
print("Radial and angular normalization / angular scale rational checks passed")
