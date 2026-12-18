from math import log
for b in [4,13,40,210,2000]:
    L=200*b*log(1+b)
    cut_log=-L+2*b*log(L)
    tail_log=L-2*b*log(L)+log(log(L))
    assert cut_log < -20 and tail_log >20
    assert (log(L)/L)**2<.0001
for lam in [.03,.2,.6,.93,.998]:
    eta=(1-lam)/8
    # Young constants put all regular terms into the higher fourth norm,
    # leaving a strict optical quartic. Perturbing three separate terms
    # by eta cannot spend the 1-lam slack.
    assert 1-lam-3*eta > (1-lam)/2
    tau=max(1,2/eta)
    for x,y in [(3.,1.),(.001,10.),(5.,6.),(21.,.003)]:
        assert 2*x*y<=eta*x*x+tau*y*y
print('Five quantitative cutoff scales and twenty strict-stability absorption checks pass')
