import mpmath as m
m.mp.dps=66
g=m.mpf(2000)
x0=m.findroot(lambda x:2*x-m.log(x)-g,(g/2,g/2+5))
sp=[1,10,100,x0-50,x0-10,x0-3,x0,x0+3,x0+10,x0+50,x0+100]
def scaled(j):
    return m.quad(lambda x:m.exp(-2*x+g)/(1+x*m.exp(g-2*x))**j,sp)
out=scaled(1)
assert abs(out-m.log(g/2))<m.mpf('.02')
for j in [2,3,4]:
    assert abs(g*scaled(j)*(j-1)-1)<m.mpf('.010')
# Exact coefficient of the anisotropic radial toy with quartic stiffness.
e=m.mpf('1e-35')
A=lambda th:1/(2+m.cos(6*th))
thetas=[m.pi*j/12 for j in range(25)]
target=m.pi/m.sqrt(3)
for j in [1,2,3]:
    if j==1:
        got=m.quad(lambda th:A(th)*m.log(1+1/(A(th)*e))/2,thetas)/m.log(1/e)
    else:
        got=m.quad(lambda th:A(th)*(1-(1+1/(A(th)*e))**(1-j))/(2*(j-1)),thetas)
    assert abs(got/ (target if j==1 else target/(j-1))-1)<m.mpf('.02')
# q=4 Poisson integrand logarithmic coefficient.
s=m.mpf('1e-26')/4
a0=-m.log(s)
raw=m.quad(lambda x:-m.expm1(-s*m.exp(x))*m.exp(-x),[0,1,10,a0,a0+20,a0+90])+m.exp(-(a0+90))
assert abs(raw/(s*m.log(1/s))-1)<m.mpf('.02')
print('Marginal Mellin coefficient, q=4 log/log-log, and q>4 anisotropic angular constants pass')
