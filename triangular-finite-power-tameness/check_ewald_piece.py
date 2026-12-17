import mpmath as m
m.mp.dps=75
def nonint(a,x):
    return m.gamma(-a)*x**a-sum((-1)**n*x**n/m.factorial(n)/(n-a) for n in range(100))
def integer(a,x):
    res=(-1)**a*x**a*(m.harmonic(a)-m.euler-m.log(x))/m.factorial(a)
    return res-sum((-1)**n*x**n/m.factorial(n)/(n-a) for n in range(100) if n!=a)
for x in map(m.mpf,['.0001','.09','.45']):
    for a in map(m.mpf,['1.05','1.9','2.35','4.22']):
        ref=m.quad(lambda t:t**(a-1)*m.exp(-x/t),[0,x,1])
        assert abs(nonint(a,x)-ref)<m.mpf('1e-65')
    for n in [2,3,5]:
        ref=m.quad(lambda t:t**(n-1)*m.exp(-x/t),[0,x,1])
        assert abs(integer(n,x)-ref)<m.mpf('1e-65')
        for a in [n-m.mpf('1e-20'),n+m.mpf('1e-20')]:
            assert abs(nonint(a,x)-ref)<m.mpf('1e-19')
print('39 independent Ewald Mellin integral/continuation identities pass')
