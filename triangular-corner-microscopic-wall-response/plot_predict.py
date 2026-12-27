"""Dimensionless gains and certified finite-cell checks. predict.py provides the curves."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from predict import J, integral_transform, regular, forecast

cases = [
    (24576,(.4324,.4334),(143.30,143.50),(139.41,140.50),(-103.47,-102.38)),
    (98304,(.5165,.517),(171.12,171.18),(170.87,171.07),(21.29,21.49)),
]
k = sum(integral_transform())
reg = regular()
colors = ["#b14d24","#00736a"]

fig,ax = plt.subplots(figsize=(9.1,5.5))
fig.subplots_adjust(top=.79,left=.11,right=.965,bottom=.22)
fig.text(.045,.926,"Why the limiting amplitude can cost energy",weight="bold",
         color="#18394d",size=17)
fig.text(.045,.864,"8–2.5 potential   /   positive gain means lower energy than the frozen strip",
         size=11,color="#455a68")
t = np.linspace(0,1.065,401)
ax.axhline(0,color="#6d7d85",lw=1.05)
ax.axvline(1,color="#a5b2b5",lw=.9,ls=":")
ax.plot(t,J*t*(2-t),ls="--",color="#748695",lw=1.7)
ax.text(.72,268,"Infinite-size limit",color="#4a6073",size=10,rotation=6)
for (n,opt,peak,half,unit),col in zip(cases,colors):
    q2,q4,h2,j1,j3,p2 = reg/n
    y = (2*J-j1)*t-(J+k*n**(-.25)+q2+h2+p2)*t**2-j3*t**3-q4*t**4
    ax.plot(t,y,color=col,lw=2.45)
    for x,val in [(.5,half),(1.,unit)]:
        ax.errorbar([x],[np.mean(val)],yerr=(val[1]-val[0])/2,
                    marker="o",ms=5.1,mfc="white",mec=col,mew=1.8,color=col)
    ax.plot(np.mean(opt),np.mean(peak),marker="D",ms=5.3,color=col)
    _,tp,_,_,_ = forecast(n,k,reg)
    assert opt[0]<tp<opt[1]
ax.annotate("N = 98,304    peak near 0.517",(.517,171.1),(.56,214),
            color=colors[1],size=10.3,weight="bold",
            arrowprops=dict(arrowstyle="-",color=colors[1],lw=1.1))
ax.annotate("N = 24,576    peak near 0.433",(.433,143.4),(.18,28),
            color=colors[0],size=10.3,weight="bold",
            arrowprops=dict(arrowstyle="-",color=colors[0],lw=1.1))
ax.annotate("Full amplitude raises energy",(1,-102.92),(.42,-125),size=9.5,
            color=colors[0],arrowprops=dict(arrowstyle="-",lw=1,color=colors[0]))
ax.set_xlim(-.005,1.077)
ax.set_ylim(-175,363)
ax.set_xticks([0,.2,.4,.6,.8,1.])
ax.set_yticks([-100,0,100,200,300])
ax.set_xlabel("Horizontal amplitude multiplier",color="#385468",labelpad=7)
ax.set_ylabel(r"Scaled gain  $G_N(t)$",color="#385468",labelpad=8)
ax.set_axisbelow(True)
ax.grid(axis="y",color="#e1e8eb",lw=.65)
ax.tick_params(axis="both",length=0,pad=5,labelsize=9.6,colors="#385468")
ax.spines[["top","right","left"]].set_visible(False)
ax.spines["bottom"].set_color("#a1aeb4")
fig.text(.045,.046,"Solid curves use the analytic expansion. Circles show interval checks. Diamonds mark optimal intervals.",
         color="#435d6d",size=9.1)
fig.savefig(Path(__file__).with_name("amplitude.png"),dpi=175)
