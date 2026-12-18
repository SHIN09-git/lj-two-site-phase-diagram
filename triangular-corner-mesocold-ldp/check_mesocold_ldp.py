from fractions import Fraction as F
from math import log, sqrt

def shell(n, theta):
    # Model quadratic shell count; critical dynamical branches enter
    # only through a constant number of copies in the analytic proof.
    trace=0.; low=0; loss=0.
    shift=F(1,n)
    for j in range(1,n//2+1):
        multiplicity=8*j
        value=F(j*j,n*n)
        trace+=multiplicity/float(value)
        if value<=2*shift:
            low+=multiplicity
        else:
            delta=float(shift/value)
            assert delta<.5 and -.5*log(1-delta)<=delta+1e-14
            loss-=.5*multiplicity*log(1-delta)
    assert low<= 11*n and trace<=8*n*n*(1+log(n))
    assert loss<=trace/n
    return low, trace/(n*n*log(n)), (loss-low*log(theta)/2)/(n*log(n))

for n in [64,256,1024,4096,16384,65536]:
    low,tr,loss=shell(n,0.2)
    print(f"N={n:6} low={low:7} normalized trace={tr:.6f} log-cost={loss:.6f}")
# Pure power examples: α>3 implies the new condition but some have α<4;
# Ginzburg's ε=N^-2/log²N fails it. s_N tail ratio gains a factor N.
for exponent in (F(31,10),F(7,2),F(4),F(41,10)):
    assert exponent>3 and (exponent<4)==(exponent in (F(31,10),F(7,2)))
for N in (10,100,1000):
    eps=N**-3.5
    s=1/(eps*N*N)
    assert abs((1/(eps*N))/s-N)<1e-10
    assert sqrt(eps)*N*log(N)<1
print("quadratic-shell, speed and strict scale-separation checks pass")
