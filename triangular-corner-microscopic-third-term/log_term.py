"""Finite part at attraction power four. The row data are used only after prediction."""
import csv
from math import log, pi, sqrt
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1
from row_sum import AREA, S, moment, parameters, theory


def finite_part():
    mp.mp.dps = 38
    one = mp.mpf(1)
    l1 = mp.pi/(3*mp.sqrt(3))
    lp = ((mp.stieltjes(1, 2*one/3)-mp.stieltjes(1, one/3))/3-mp.log(3)*l1)
    assert abs(lp-mp.dirichlet(1,[0,1,-1],1)) < 1.e-29
    fp = 2*(lp+(mp.euler-mp.log(3))*l1)
    return float(fp/64+mp.pi/(96*AREA)*(mp.log(2)+mp.mpf("1.5")-mp.euler))


def deriv(om):
    def first(t):
        return t*t*log(t)*(pi/2*np.sinc((t-1)/2)/(1+t))**2
    def last(t):
        return .5*t*t*log(t)/(1-t*t)**2
    val = quad(first,0,2,epsabs=1.e-12,epsrel=1.e-12)[0]
    val += quad(last,2,np.inf,epsabs=1.e-12,epsrel=1.e-12)[0]
    val += quad(last,2,np.inf,weight="cos",wvar=pi,epsabs=1.e-12)[0]
    return om**3*(pi/2*log(om)+4/pi*val)


def predict(p):
    tau,power,dz,cz,h,om = parameters(p,4)
    hlog = dz*tau*pi/(576*AREA)
    hreg = dz/6*(S(p-2)/64-tau*finite_part())
    ht = (power*h/tau-dz*S(4)/24)/cz
    i0 = pi*om/2
    i2 = i0*om**2
    lead = 2/AREA*hlog*i2
    assert abs(lead-theory(p,4)) < 1.e-12
    nxt = 2/AREA*(ht*i0+hreg*i2+hlog*deriv(om))
    return lead,nxt


def split_heat(half):
    """Poisson decomposition at heat time 1 on the index-three lattice."""
    a,b = np.mgrid[-half:half+1, -half:half+1]
    n = a*a+a*b+b*b
    n = n[n > 0]
    first = (np.exp(-3*n)/(3*n)).sum()
    dual = exp1((pi/AREA)**2/3*n).sum()
    fp = first-1+(np.euler_gamma+dual)*pi/(3*AREA)
    return fp/64+pi/(96*AREA)*(log(2)+1.5-np.euler_gamma)


def controls():
    assert abs(split_heat(4)-split_heat(8)) < 1.e-14
    assert abs(split_heat(8)-finite_part()) < 1.e-14
    for om in (1,parameters(10,4)[-1]):
        step = 1.e-5
        diff = (moment(om,2+step)-moment(om,2-step))/(2*step)
        assert abs(diff-deriv(om)) < 5.e-9


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    controls()
    lead,nxt = predict(10)
    print("lead, next",lead,nxt,flush=True)
    rows = []
    with Path(__file__).with_name("averaged.csv").open(encoding="ascii") as file:
        for row in csv.DictReader(file):
            if int(row["p"]) != 10 or float(row["q"]) != 4:
                continue
            n = int(row["N"])
            value = float(row["D_averaged_trial"])
            forecast = lead-nxt/log(sqrt(n))
            raw,corrected = value/lead-1,value/forecast-1
            effective = (lead-value)*log(sqrt(n))
            print(n,forecast,value,corrected,effective)
            rows.append([n,*[f"{x:.12g}" for x in
                             (value,lead,nxt,forecast,raw,corrected,effective)]])
    assert len(rows)==6 and max(abs(float(r[6])) for r in rows)<.001
    with Path(__file__).with_name("log_comparison.csv").open("w",encoding="ascii",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow(["N","trial","D4","C4","with_finite_part","trial_over_D4_minus_one",
                         "trial_over_corrected_minus_one","effective_C4"])
        writer.writerows(rows)
