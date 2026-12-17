import mpmath as m
import sympy as S
m.mp.dps=40
x,A,H,J=S.symbols('x A H J')
dd=-2*A/(1-A*x)+H/(1-H*x)+J/(1-J*x)
num=(H-A)*(1-J*x)-(A-J)*(1-H*x)
assert S.cancel(dd-num/((1-A*x)*(1-H*x)*(1-J*x)))==0
Z=lambda u:6*m.zeta(u)*m.dirichlet(u,[0,1,-1])
E=lambda u:(1-3**(-u))*Z(u)
HH=lambda p:(3*p+2)*Z(p/2)/E((p+2)/2)
JJ=lambda p:(p+2)*E((p+4)/2)/E((p+2)/2)
for p,q,root,nl,harm in [('3','2.5','.611371227730562','2044.498538','256.483730'),
                         ('4.2','4','.990722407649496','.531123579','0'),
                         ('12','6',None,None,None)]:
    p,q=m.mpf(p),m.mpf(q); r=(p+2)/2;s=(q+2)/2; tz=E(r)/E(s)
    X=min(1,HH(p)/HH(q))
    f=lambda x:4*((p+2)-(q+2)*x)**2-3*(HH(p)-HH(q)*x)*(JJ(p)-JJ(q)*x)
    assert f(0)<0
    if root is None:
        assert f(X)<0
    else:
        xx=m.findroot(f,m.mpf(root))
        assert 0<xx<X and m.diff(f,xx)>0
        a=lambda x:(x*tz)**(1/(p-q))
        K=lambda x:3*p/2*a(x)**(-p-2)*(E(r)-x*tz*E(s))
        assert abs(xx-m.mpf(root))<m.mpf('1e-14')
        assert abs(K(xx)-m.mpf(nl))<m.mpf('1e-5')
        assert abs(K(X)-m.mpf(harm))<m.mpf('1e-5')
print('Exact derivative identity and three pinned nonlinear regimes pass')
