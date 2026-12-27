"""Illustrate the wall transition. Plotting uses floating point, never for exclusions."""
import csv
from pathlib import Path
import numpy as np
from numpy import pi, sin, cos, sqrt, tan
from scipy.optimize import root, brentq
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
E=.13292676456115458
B0=.39781515791750913
STAR=.8288436173468188
SIG=pi/2
DARK="#132f43"
GRAY="#567081"
BLUE="#166999"
TEAL="#008675"
RUST="#bf4e23"
GOLD="#906714"
VIOLET="#6954a0"


def same(th):
    r=sqrt(2*(1-th)/3)
    k=sqrt(3*(1+th)/(1-th))
    phi=brentq(lambda a:2*k/tan(a/k)-(k*k+3)/tan(a)-2*tan(a),
               1e-4,pi/2-1e-12,xtol=1e-14)
    x=4*tan(phi)**2/(k*k+3+4*tan(phi)**2)
    u=2*x-1
    tau=np.arccos(u)-u*sqrt(1-u*u)+2*r*(2*phi+(3*x-k*k*(2-x))*x/tan(phi)/2)
    return u,phi,tau


def solve(th,guess):
    r=sqrt(2*(1-th)/3)
    C=sqrt(4-3*r*r)
    u,phi,tau=same(th)
    if th<=E:
        return np.array([u,2*phi,0,1,tau,2*tau-SIG])
    def eq(triple,full=False):
        u,l,T=triple
        nu=sqrt(1-u*u)
        q=l*r/C
        a=(3-u)*cos(q)+C*nu*sin(q)
        B=(3-u)/C*sin(q)-nu*cos(q)
        b=r*B
        A=3+b*T/2
        d=-(1+u)*cos(l)+r*nu*sin(l)
        dp=(1+u)*sin(l)+r*nu*cos(l)
        if full:
            chi=np.arccos(u)+r*(4*l+2*T)-3*(1-r*r)*(B+nu)
            return np.array([u,l,T,B,tau,chi])
        return [A-a,dp-(2*A*sin(T)+b*(1+2*cos(T)))/3,d-(A*(2*cos(T)-1)-2*b*sin(T))/3]
    triple=root(eq,guess,tol=1e-12).x
    assert max(abs(np.array(eq(triple))))<1e-10
    assert -1<triple[0]<1 and min(triple[1:])>0 and sum(triple[1:])<=pi
    return eq(triple,True)


def path(th,data):
    u,l,T,B,*_=data
    r=sqrt(2*(1-th)/3)
    C=sqrt(4-3*r*r)
    psi=np.arccos(u)
    a=np.linspace(0,psi,300)
    first=np.cos(a)
    q=np.linspace(0,l,240)
    face=3-(3-u)*cos(q*r/C)-C*sin(psi)*sin(q*r/C)
    center=np.arcsin(-u)/r if th<E else T/2
    b=np.linspace(-center,0,140)
    times=np.r_[a/r,psi/r+q,psi/r+l+center+b]
    s=np.r_[first,face,np.sin(b*r) if th<E else r*B*b]
    times=(times-times[-1])/times[-1]
    assert abs(face[-1]-s[-140])<1e-9
    return np.r_[times,-times[-2::-1]],np.r_[s,-s[-2::-1]]


def interior(th,data):
    u,l,T,B,*_=data
    r=sqrt(2*(1-th)/3)
    b=r*B
    q=np.linspace(0,T,200)
    a=3+b*T/2
    S=b*(q-T/2)
    z=(S+a*cos(q)-b*sin(q))/3
    assert abs(1-z[0])<1e-10
    return 1-z[::-1],1-z


def field():
    rows=list(csv.DictReader((OUT/'opposite.csv').open(encoding='ascii')))
    coords={row['case']:float(row['theta']) for row in rows}
    mesh=np.unique(np.r_[np.linspace(.001,.99,700),1-np.logspace(-2,-7,170),
                         list(coords.values()),E,B0,STAR,.08])
    guess=(0,1.84,0)
    values={}
    for th in mesh:
        values[th]=solve(th,guess)
        if th>E:
            guess=values[th][:3]
    for row in rows:
        t=coords[row['case']]
        u,l,T,B,tau,chi=values[t]
        target=[float(row[k]) for k in ['psi','left_face_time','T','center_Sdot_over_r',
                                        'tau_over_sigma','chi_over_sigma']]
        assert max(abs(np.array(target)-[np.arccos(u),l,T,B,tau/SIG,chi/SIG]))<1e-8
    assert abs(values[B0][3])<1e-10 and abs(values[STAR][4]-SIG)<1e-10
    return coords,mesh,values

def main():
    coords,mesh,values=field()
    ts=np.r_[0,mesh,1]
    tau=np.r_[2,[q[4]/SIG for q in values.values()],0]
    chi=np.r_[3,[q[5]/SIG for q in values.values()],1]
    speed=np.r_[1,[q[3] for q in values.values()],-1]
    examples=[(.08,GOLD,r'$\theta=0.08$'),(coords['Mie 12-6'],RUST,'12–6'),
              (B0,VIOLET,r'$\theta_b$'),(coords['Mie 8-2.5'],TEAL,'8–2.5')]
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
                     "axes.labelcolor":DARK,"axes.titlecolor":DARK,"text.color":DARK,
                     "xtick.color":GRAY,"ytick.color":GRAY,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.edgecolor":"#b4c6d0","axes.linewidth":.8,
                     "legend.handlelength":1.6,"legend.columnspacing":1.4,
                     "xtick.major.size":3,"ytick.major.size":3})
    fig=plt.figure(figsize=(11.5,8.15),dpi=170)
    grid=fig.add_gridspec(2,2,left=.08,right=.965,bottom=.12,top=.85,hspace=.51,wspace=.27)
    ax,bx,cx,dx=[fig.add_subplot(x) for x in grid]
    fig.text(.08,.945,"Three transitions in the six-well wall metric",fontsize=18,weight='bold')
    fig.text(.08,.91,"The opposite-wall path leaves the shared edge before its central velocity reverses.",fontsize=11,color=GRAY)
    for a,title in zip([ax,bx,cx,dx],['A    Relative wall costs','B    Velocity at the midpoint',
                                      'C    Total color along the opposite wall','D    Approach to the shared edge']):
        a.set_title(title,loc='left',pad=11,weight='bold',fontsize=11.8)
        a.set_axisbelow(True)
        a.grid(axis='y',lw=.65,color='#e1eaf0')
    for a in [ax,bx]:
        a.set_xlim(0,1)
        a.set_xlabel(r'Coupling $\theta$')
    ax.set_ylim(0,3.14)
    ax.set_yticks([0,1,2,3])
    ax.set_ylabel(r'Distance / $\sigma$')
    ax.plot(ts,chi,c=DARK,lw=2.4)
    ax.plot(ts,tau,c=BLUE,lw=2.2)
    ax.axhline(1,c=GRAY,ls='--',lw=1)
    ax.scatter([STAR],[1],s=48,c=BLUE,zorder=3,ec='white')
    ax.text(.035,2.65,r'Opposite  $\chi$',color=DARK)
    ax.text(.035,1.61,r'Same sum  $\tau$',color=BLUE)
    ax.text(.035,.68,r'One step  $\sigma$',color=GRAY)
    ax.annotate(r'$\theta_*=0.829$',(STAR,1),(.52,.33),color=BLUE,
                arrowprops={'arrowstyle':'-','color':BLUE,'lw':.85})
    bx.set_ylim(-1.11,1.16)
    bx.set_yticks([-1,-.5,0,.5,1])
    bx.set_ylabel(r'$\dot S/r$')
    bx.axhline(0,c=GRAY,lw=1)
    bx.axvspan(0,E,color='#f3eddb')
    bx.axvline(E,c=GOLD,ls=':',lw=1.15)
    bx.plot(ts,speed,c=DARK,lw=2.15)
    for t,col,label in examples:
        bx.scatter(t,values[t][3],s=47,ec='white',fc=col,zorder=4)
    bx.text(E+.045,.85,r'$\theta_e=0.133$',color=GOLD)
    bx.text(B0+.012,.14,r'$\theta_b=0.398$',color=VIOLET)
    bx.text(.285,.4,'12–6',color=RUST)
    bx.text(.78,-.3,'8–2.5',color=TEAL)
    cx.set_xlim(-1,1)
    cx.set_xticks([-1,-.5,0,.5,1])
    cx.set_ylabel(r'$S=x+y+z$')
    cx.set_xlabel('Time relative to the midpoint, scaled to [−1, 1]')
    cx.set_ylim(-1.06,1.06)
    cx.set_yticks([-1,-.5,0,.5,1])
    cx.axvline(0,lw=.8,c='#c4d0d7')
    for t,col,label in examples:
        time,S=path(t,values[t])
        cx.plot(time,S,c=col,lw=1.95,label=label)
        if t>E:
            p,q=interior(t,values[t])
            dx.plot(p,q,c=col,lw=2.2,label=label)
            dx.scatter([p[0],p[-1]],[q[0],q[-1]],s=19,c=col,zorder=3)
        else:
            dx.scatter([0],[0],s=54,c=col,zorder=4,ec='white',label=label)
    cx.legend(loc='upper right',frameon=False,ncol=2,fontsize=9.5)
    dx.set_xlim(-.012,.47)
    dx.set_ylim(-.014,.47)
    dx.set_xlabel(r'Distance from the lower face  $1+y$')
    dx.set_ylabel(r'Distance from the upper face  $1-z$')
    dx.axhline(0,c=GRAY,lw=.85)
    dx.axvline(0,c=GRAY,lw=.85)
    dx.legend(loc='upper right',frameon=False,ncol=2,fontsize=9.5)
    dx.text(.455,.301,'Dots mark face contacts',ha='right',fontsize=9.5,color=GRAY)
    fig.text(.08,.03,r'12–6 and 8–2.5 denote Mie powers. The origin in D represents the entire shared edge. Endpoint values are limits.',
             color=GRAY,fontsize=9.4)
    fig.savefig(OUT/'wall.png',metadata={'Software':'Matplotlib'})
    plt.close(fig)


if __name__=="__main__":
    main()
