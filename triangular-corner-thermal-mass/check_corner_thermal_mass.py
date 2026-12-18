from fractions import Fraction as F
import mpmath as m
m.mp.dps=55
def Z(u):return 6*m.zeta(u)*m.dirichlet(u,[0,1,-1])
def E(u):return (1-3**(-u))*Z(u)
def H(x):return (3*x+2)*Z(x/2)/E((x+2)/2)
def J(x):return (x+2)*E((x+4)/2)/E((x+2)/2)
def G(p,q):
    d=p-q
    return (H(p)-H(q))*(J(p)-J(q))/(d*d)
qent=m.findroot(lambda q:m.diff(H,q)*m.diff(J,q)-m.mpf(2)/3,(m.mpf('3.8'),m.mpf('4.4')))
assert m.mpf('3.77569')<qent<m.mpf('4.36843')
for qq in map(m.mpf,['2.7','3','3.9']):
    pc=(m.findroot(lambda p:H(p)-H(qq),(m.mpf(8),m.mpf(12))) if qq<m.mpf('3.77569') else qq)
    l=max(pc+m.mpf('.00001'),qq+m.mpf('.00001'));u=m.mpf(55)
    assert G(l,qq)<m.mpf(2)/3<G(u,qq)
    for k in range(80):
        p=(l+u)/2
        if G(p,qq)<m.mpf(2)/3:l=p
        else:u=p
    ent=(l+u)/2;pnl=m.findroot(lambda p:G(p,qq)-m.mpf(4)/3,(ent+m.mpf('.001'),ent+2))
    assert pc<ent<pnl
    print(float(qq),float(pc),float(ent),float(pnl))
K=F(4,3)
assert K/(3-F(2,3))/(K/3)==F(9,7)
beta=m.mpf('2.3');C=m.mpf('1.8');alpha=m.mpf('3.1')
r=m.mpf('0.031')
for lam in map(m.mpf,['.4','1','2','3.7']):
    gg=m.sqrt(2*lam*alpha*beta)
    def lo(z):
        A=alpha*r*r
        rad=C*r*r+12*beta*z*z
        ang=C*r*r+4*beta*z*z
        return m.log((A*rad-(2*gg*z*r)**2)*ang)
    check=m.diff(lo,0,2)/2
    want=8*beta*(2-lam)/(C*r*r)
    assert abs(check-want)<m.mpf('1e-45')
print('q_ent',float(qent),'; three unique-branch brackets and four Schur trace signs pass')
