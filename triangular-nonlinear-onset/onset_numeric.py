"""Diagnostics for the nonlinear release threshold. Not a molecular simulation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triangular-marginal-power'))
from marginal_numeric import z,E
import mpmath as mp


def coeff(p,q):
    p,q=mp.mpf(p),mp.mpf(q)
    r=(p+2)/2;s=(q+2)/2
    er=E(r);t=er/E(s)
    L=(3*p+2)*z(p/2)-(3*q+2)*t*z(q/2)
    B=(p+2)*E(r+1)-(q+2)*t*E(s+1)
    F=(L*B)*1/(p-q)**2-4*er**2/3
    return L,B,t,F


def main():
    L,B,t,F=coeff(12,6)
    lam=mp.mpf(4)/3*(12-6)**2*E(7)**2/(L*B)
    assert .47082<float(lam)<.47083
    print('12-6 elastic relaxation ratio',float(lam))
    for e in ['.0001','.00005','.00001']:
        eps=mp.mpf(e);q=2+eps
        H=(3*q+2)*z(q/2)/E((q+2)/2)
        plin=(H-2)/3
        a,b=1.001*plin,3*plin
        assert coeff(a,q)[3]<0<coeff(b,q)[3]
        for _ in range(90):
            p=(a+b)/2
            if coeff(p,q)[3]<0:a=p
            else:b=p
        p=(a+b)/2
        print('epsilon',e,'linear scaled',float(plin*eps),'nonlinear scaled',float(p*eps),
              'ratio',float(p/plin))
        for P in [4,6]:
            u=mp.mpf(P)/eps
            L,B,t,F=coeff(u,q)
            lam=mp.mpf(4)/3*(u-q)**2*E((u+2)/2)**2/(L*B)
            assert L>0 and (lam>1)==(P==4)
            print('  P',P,'lambda',float(lam))


if __name__=='__main__':
    main()
