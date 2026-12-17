import mpmath as mp
mp.mp.dps=68

# Compare the independent hypergeometric exact radial integral with the
# singular Beta and logarithmic asymptotics for q<4.
def radial(s,m,e):
    al=2/s
    return e**(-m)*mp.hyp2f1(m,al,1+al,-1/e)/2
for ss,ms in [('0.7',3),('1.0',2),('1.4',2),('1.5',3),('1.8',4)]:
    s=mp.mpf(ss);m=ms;al=2/s
    e=mp.mpf('1e-36')
    wanted=mp.log(1/e)/s if m==al else mp.beta(al,m-al)*e**(al-m)/s
    assert abs(radial(s,m,e)/wanted-1)<mp.mpf('.026')
    if m==al:
        exact=(mp.log((1+e)/e)+e/(1+e)-1)
        assert abs(exact/radial(s,m,e)-1)<mp.mpf('1e-57')
    else:
        C=(-1)**(m-1)*mp.gamma(m)*mp.beta(al,m-al)
        falling=mp.fprod(al-j for j in range(m))
        assert abs(C/falling-mp.pi/(al*mp.sin(mp.pi*al)))<mp.mpf('1e-60')
for qq in ['2.7','3','3.4']:
    q=mp.mpf(qq);b=q/2-1
    # Integrate positive absolute Mellin tail after a stable variable map.
    raw=mp.quad(lambda x:-mp.expm1(-mp.exp(x))*mp.exp(-b*x),[-500,-10,0,10,500])
    assert abs(raw/(mp.gamma(1-b)/b)-1)<mp.mpf('1e-50')
print('Five exact radial asymptotics, three Gamma tails, and sign/prefactor identities pass')
