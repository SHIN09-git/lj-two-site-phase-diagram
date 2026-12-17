import math
import numpy as np
q=1.35
for d in [1,2]:
    Omega=1 if d==1 else math.sqrt(3)/2
    for mix in [[(1,1)],[(1,1),(-2**d,4)],[(-1,1),(2**d,4)]]:
        Ft=sum(A*(math.pi/t)**(d/2)*math.exp(-q*q/(4*t)) for A,t in mix)
        expectL=q*q*Ft
        expectZ=-sum(2*t*A*(math.pi/t)**(d/2)*(1-math.exp(-q*q/(4*t))) for A,t in mix)
        assert min(expectL,expectZ)<0
        for a in [.41,.21]:
            n=int(math.ceil(14/a))
            z=np.arange(-n,n+1)
            if d==1:
                X=a*z; R2=X*X
            else:
                i,j=np.meshgrid(z,z)
                X=a*(i+j/2); R2=X*X+(a*j*math.sqrt(3)/2)**2
            w=1-np.cos(q*X)
            lhsL=lhsZ=0
            for A,t in mix:
                g=A*np.exp(-t*R2)
                lhsL+=np.sum((4*t*t*X*X-2*t)*g*w)
                lhsZ+=np.sum(-2*t*g*w)
            assert abs(a**d*Omega*lhsL-expectL)<.015
            assert abs(a**d*Omega*lhsZ-expectZ)<.015
print('Twelve direct Bravais force-constant sums verify both continuum signs and zero-moment cancellations')
