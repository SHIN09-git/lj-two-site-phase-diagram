import mpmath as m
m.mp.dps=68

e=m.mpf('1e-42')
for ss,j in [('1',4),('1.2',3),('1.5',3),('1.8',3),('2',2)]:
    s=m.mpf(ss);u=3/s;z=u+m.mpf('.5')
    a=e**(m.mpf('.5')-j)*m.hyp2f1(j-m.mpf('.5'),u,1+u,-1/e)/3
    b=m.log(1/e)/s if j==z else m.beta(u,j-z)*e**(z-j)/s
    assert abs(a/b-1)<m.mpf('.025')
g=m.mpf(1600)
x0=m.findroot(lambda x:2*x-m.log(x)-g,(g/2,g/2+6))
def diff(x):
    y=m.exp(2*x-g)/x
    return -m.expm1(-m.mpf('1.5')*m.log1p(y))/x**m.mpf('1.5')
sp=[1,30,300,x0-60,x0-15,x0,x0+15,x0+60]
delta=m.quad(diff,sp)+2/m.sqrt(x0+60)
assert abs(delta*m.sqrt(g)/(2*m.sqrt(2))-1)<m.mpf('.006')
for beta in [m.mpf('.4'),m.mpf('2.6')]:
    x=beta*m.sqrt(e)/2
    assert abs(m.log(m.sinh(x)/x)/(beta**2*e/24)-1)<m.mpf('1e-22')
for ii in [m.mpf('.7'),m.mpf('1.2')]:
    exact=m.quad(lambda r:r/(e*ii+r*r)**m.mpf('1.5'),[0,m.sqrt(e),m.mpf('.01'),1])
    assert abs(exact*m.sqrt(ii*e)-1)<m.mpf('1e-19')
print('Five quantum radial singularities, the q=4 finite-cusp constant, and gap/classical checks pass')
