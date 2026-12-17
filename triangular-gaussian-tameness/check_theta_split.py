import mpmath as m
m.mp.dps=68
M=2
def norm(i,j):return i*i+i*j+j*j
for q in map(m.mpf,['1e-12','.04','.55']):
    for x,y in [(m.mpf('.5'),m.mpf('-.5')),(m.mpf('.4'),m.mpf('.49')),(m.mpf('.3'),m.mpf('-.1'))]:
        u=2*x+y;v=x+2*y
        ref=out=m.mpf(0)
        for i in range(-32,33):
            for j in range(-32,33):
                Q=norm(i,j);w=q**(Q-u*i-v*j);ref+=w
                if abs(i)+abs(j)<8*M:out+=w
                else:
                    sign=lambda k:1 if k>=0 else -1
                    a=Q-M*(abs(i)+abs(j))
                    assert 2*a>=Q
                    out+=q**a*(q**(M-sign(i)*u))**abs(i)*(q**(M-sign(j)*v))**abs(j)
        assert abs(out-ref)<m.mpf('1e-63')
# Unit real lattice norm m^2+mn+n^2. Its primitive reciprocal dual has
# angle 120 degrees; replacing the sign of second reciprocal coordinate gives +.
for s in map(m.mpf,['.09','.31','.88']):
    for x,y in [(m.mpf('.42'),m.mpf('.31')),(m.mpf('.12'),m.mpf('-.2'))]:
        real=sum(m.exp(-s*norm(i,j))*m.cos(2*m.pi*(x*i-y*j)) for i in range(-52,53) for j in range(-52,53))
        B=16*m.pi*m.pi/3
        dual=(2*m.pi/(m.sqrt(3)*s))*sum(m.exp(-B*norm(i-x,j-y)/(4*s)) for i in range(-14,15) for j in range(-14,15))
        assert abs(real-dual)<m.mpf('1e-45'),(s,x,y,real,dual)
print('Nine four-quadrant expansions and six direct/dual Gaussian theta probes pass')
