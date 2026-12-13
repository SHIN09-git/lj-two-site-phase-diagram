"""Uniform large-N constants for the *optional* strict monotonicity result.
Pure Python 3.10+, using interval operations defined in certify.py.
Run: python -B uniform.py (also run certify.py to verify the limit enclosure).
"""
from certify import (Q, F, I, ZERO, ONE, PI, S, a, b, expneg, poly, comb,
                     check, zeta, Path, certificate)
A=Q('.987');B=Q('.991');R=I(A.l,B.h)
check(a.within('.99019','.99020') and b.within('.8575','.8576'),'bulk')
Haa=156*zeta(12)*R.inv()**14-84*zeta(6)*R.inv()**8
check(Haa.h<100*S,'horizontal curvature')

def near(h,y):
    # Pair sum over m=-12..12, absolute bounds for both omitted tails.
    P=AA=AY=YY=ZERO
    for m in range(-12,13):
        t=Q(m)+h
        t2=t*t
        w=(R**2*t2+y**2).inv()
        g=6*w**4*(1-w**3)
        u=42*w**8-24*w**5
        P=P+2*y*g
        AA=AA+4*(R*t2)**2*u+2*t2*g
        AY=AY+4*R*t2*y*u
        YY=YY+4*y**2*u+2*g
    # Bound by 2*240 / (5*A^8*(12-1/2)^5) < .001 for each derivative.
    err=Q('.001').wide()
    return P+err,AA+err,AY+err,YY+err

check((480/(5*A**8*Q('11.5')**5)).h<Q('.001').l,'near tail')
def boxes(half,lo,hi,test):
    stack=[(Q(lo),Q(hi))]
    n=0
    while stack:
        l,h=stack.pop()
        r=I(l.l,h.h)
        if test(*near(half,r)):
            n+=1
        else:
            check(h.h-l.l>S//10**6,f'near grid {lo} {hi} {l.show(8)}')
            mid=(l+h)/2
            stack.extend([(l,mid),(mid,h)])
    return n

def direct_tests():
    rows=[]
    for h,lo,hi in [(0,'15/16','65/64'),(ONE/2,'13/16','29/32')]:
        rows.append(boxes(h,lo,hi,lambda P,X,M,Y:X.h<32*S and M.abs_up().h<100*S))
    rows.append(boxes(ONE/2,'.850','.866',lambda P,X,M,Y:Y.l>100*S))
    rows.append(boxes(ONE/2,'.857','.860',lambda P,X,M,Y:
                      P.within('-2','0') and M.within('20','45') and Y.l>115*S))
    check(near(0,Q('15/16'))[0].h< -5*S,'core bottom')
    check(near(0,Q('65/64'))[0].l> S,'core top')
    print('Nearest-row interval boxes:',rows)

def remote_tests():
    d=Q('.85')
    z=4*PI*d/B
    check(z.l>10*S,'frequency')
    e=expneg(z);check((128*e).h<S,'harmonic ratio')
    bounds=[]
    for op in (1,2):
        u=ZERO
        for p in (3,6):
            s=2*p-1
            c=PI*comb(2*p-2,p-1)*(1 if p==6 else 2)/4**(p-1)/A
            value=ZERO
            for j,v in enumerate(poly(p)):
                m=s-j
                H=m+z if op==1 else m*(m+1)+2*m*z+z*z
                value=value+Q(v)*z**j*H
            h=2*c/d**(s+op)*value*e/(1-128*e)
            u+=h*Q(F(2)**(7-s-op))
        bounds.append(u)
    # Add both zero modes for |W_YY|, two copies of AC for phase force.
    dc=30*3*PI/(4*A*d**7)+132*PI*comb(10,5)/(4**5*A*d**13*64)
    check((2*bounds[0]).h<Q('1.5').l and (dc+bounds[1]).h<260*S,'long rows')
    print('k^7*|delta WY| and k^7*|WYY| bounds:',
          (2*bounds[0]).show(6),(dc+bounds[1]).show(6))
    q=17
    U=8*10**6*(2*q)**6*q**3*(5*q)**7*expneg(Q(5*q))
    rho=(Q(18)/17)**16*expneg(Q(5))
    check(rho.h<S and (U/(1-rho)).h<S,'AC image remainder')
    print('AC image error times N^6 <=',(U/(1-rho)).show(9))

def env(j):
    t=abs(j)
    return F(16,100) if t==0 else min(F(6,1000),F(6,100*t**5))
def kernel(j):
    t=abs(j)
    return F(5) if t==0 else (F(5,2) if t==1 else F(9,t**5))
def envelope():
    check(260*(zeta(6)-1).h<5*S and 260*(zeta(6)-zeta(7)).h<Q('2.5').l,
          'kernel at 0,1')
    check((Q('.012')+Q('.12')*(zeta(5)-1)).h<Q('.017').l,'non-core l1')
    check((Q('1.5')*(zeta(6)-1)).h<Q('.03').l,'central phase mismatch')
    # Integers |j|>100: bound kernel by 5.
    tail=2*5*F(6,100)/(4*100**4)
    ratios=[]
    for i in range(40):
        c=sum(kernel(i-j)*env(j) for j in range(-100,101))+tail
        if i==0:
            check(c+F(3,100)<1,'central residual')
            continue
        ratios.append((c+F(1,20*i**5))/env(i))
    check(max(ratios)<100,'envelope, short range')
    check((10+18*(zeta(5)-1)).h<11*S,'kernel l1')
    far=(9*F('0.16')+9*F(4,3)**5*F('.017')+
         11*F('.06')*F(4,3)**5+F('.06')*4**5*18/(4*10**4)+F('.05'))
    check(far<6,'envelope, far range')
    print('Envelope max ratio i=1..39:',Q(max(ratios)).show(5),
          'i>=40:',Q(far/F('.06')).show(5))

def constants():
    check(zeta(5).h<Q('1.04').l,'zeta 5')
    Imax=8*F('1.04')*(F('.16')**2+2*F('.16')*F('.017')*F(4,3)**5+F('.017')**2*32)
    check(Imax+F(1,32**1)<1,'energy image and horizontal derivative')
    check(Imax/F('.987')+F(1,32**1)<1,'horizontal image')
    force=2*240*F('.18')*F(33,16)**4/4+F(1,32**2)
    check(force<401,'force image')
    # For the image DC curvature, 240 is valid even for Y>=.85k.
    d=Q('.85')
    dc=30*3*PI/(4*A*d**7)+132*PI*comb(10,5)/(4**5*A*d**13*64)
    check(dc.h<240*S,'DC curvature 240')
    check(F('1.35')/(16*32)<F('.99019')-F('.987'),'horizontal strip')
    err=F(1,32**5)+F(1024,16)*(F('.00012')+F(401,32**4))
    check(err<F('.04'),'slope error')
    H=3*F(35,8)**4+401
    check(H<1510,'vertical residual')
    lower=8*(F('1.25')/150)**2*F(32,33)**2- F(2,32**3)-F(1510**2,32*32**6)
    check(lower>F('.0003'),'positive gap')
    print('Monotonicity margin times N^2 >=',Q(lower).show(9))

if __name__=='__main__':
    direct_tests(); remote_tests(); envelope(); constants()
    profile=Path(__file__).with_name('half_profile.txt').read_text(encoding='ascii').split()
    check(all(Q(x).l>=0 and Q(x).h<=Q(env(i)).l for i,x in enumerate(profile[:9])),
          '8-seed envelope')
    certificate([Q(x) for x in profile[:9]])
    print('All auxiliary uniform checks passed.')
