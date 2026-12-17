from fractions import Fraction as Q
p=12; w=1200; e=Q(1,400); P=16; hard=Q(1,100)
b=p+e*(p+w); lower=p-e*(p+w)-P*hard
assert 8<lower<b<16
d_cos=e*(w*w-p*(p+1)); d_sin=e*(2*p+1)*w
core=P*(P+1)*hard
assert p*(p+1)+d_cos+d_sin+core<4000
assert -p*(p+1)+d_cos>3400
assert -p*(p+1)-d_cos+core<-3700
t=Q(4,3)**6*(Q(1,3**11)+Q(1,10*3**10))
assert t<Q(1,20000)
t+=Q(1,3**6)+Q(1,4**6)
assert t<Q(1,500)
assert Q(3400,4)-4000*t>800
assert -Q(3700,4)+16+4000*t < -900
assert hard < 1-e
print('Exact derivative bounds and W(k)-weighted shell tail certify infinitely many windows')
