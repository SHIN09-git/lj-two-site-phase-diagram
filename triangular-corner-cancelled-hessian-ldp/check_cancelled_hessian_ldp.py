from math import log,sqrt

# In a 60° primitive basis the 120° rotation maps (i,j) to (-i-j,i).
# χ_K(i,j)=2i+j mod 3 is unchanged. Integer e^(2πi/3) algebra.
def rot(R):
    i,j=R
    return -i-j,i
def phase(R):
    return (2*R[0]+R[1])%3
def mul(a,b):
    x,y=a;z,w=b
    return (x*z-y*w,x*w+y*z-y*w)
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def char(k):
    return ((1,0),(0,1),(-1,-1))[k%3]
checks=0
for i in range(-20,21):
  for j in range(-20,21):
    R=(i,j)
    orbit=[R,rot(R),rot(rot(R))]
    assert rot(orbit[-1])==R
    assert {phase(v) for v in orbit}=={phase(R)}
    for sigma,tau in ((1,1),(1,-1),(-1,-1)):
        def coeff(v):
            k=phase(v)
            return mul(mul(sub(char(sigma*k),(1,0)),sub(char(tau*k),(1,0))),
                       sub(char(-(sigma+tau)*k),(1,0)))
        for a in range(2):
            for b in range(2):
                assert sum(v[a]*coeff(v)[b] for v in orbit)==0
        checks+=1
for N in [128,1024,8192,65536]:
    L=log(N+2)
    alpha=sqrt(L)/N
    beta=1/(N*sqrt(L))
    assert abs(alpha*beta*N*N-1)<1e-12
    determinant_cost=N*N*alpha+N*N*L*beta
    assert abs(determinant_cost/(N*sqrt(L))-2)<1e-12
    eps=N**-3*L**-.75
    assert eps*N**3*sqrt(L)<1<eps*N**3*L
print(f"{checks} exact same/opposite-valley orbit checks and 4 scale witnesses")
