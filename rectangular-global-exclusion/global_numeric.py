"""Independent raw acoustic table beyond the stable rectangle."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rectangular-inplane-window'))
from window_numeric import raws,vals
import numpy as np


def main():
    th=np.linspace(0,np.pi/2,1201)
    x,y=np.cos(th),np.sin(th)
    for h in [1.012,1.02,1.07,1.2,1.4,2,4,12,20]:
        A,B,U,V=raws(h)
        t=U[3,1]/V[3,1]
        C=U-t*V
        a=C[0,0]*x*x+C[1,0]*y*y
        b=C[0,1]*x*x+C[1,1]*y*y
        c=C[2,2]*x*y
        L=(a+b-np.hypot(a-b,2*c))/2
        j=L.argmin()
        assert L[j]<0
        # Use a genuinely finite wave as cross-check, not only the
        # second-order Taylor coefficient used to choose its direction.
        v=vals(A,B,t,.001*np.array([x[j],y[j]]))[0]
        assert v<0
        print(h,'tX',t,'smallest sampled acoustic',L[j],
              'phase direction deg',np.rad2deg(th[j]),'finite small wave',v)


if __name__=='__main__':
    main()
