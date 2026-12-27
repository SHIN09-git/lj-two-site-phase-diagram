"""Illustrate the two wall minimizers and the critical cap limit."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from wall_examples import CASES


def wall(row, y):
    om = np.sqrt(2/(9*row["h"]))
    a, alpha = np.pi/(2*om), row["alpha"]
    li, lo = np.sqrt(4/(3*alpha)), np.sqrt(16/(9*alpha))
    p = row["g"]*2*om/9/(4*alpha*om**2+4/3)
    t = 2*om*p/(li/np.tanh(li*a)+lo)
    v = np.minimum(abs(y),1.)
    inside = p*np.sin(np.pi*v)+t*np.sinh(li*a*v)/np.sinh(li*a)
    outside = t*np.exp(-lo*a*np.maximum(0,abs(y)-1))
    w = np.sign(y)*np.where(abs(y) < 1, inside, outside)
    return w/np.max(abs(w)), 1/(lo*a)


DARK, BLUE, RUST, GRAY, PAPER = "#163543", "#116b7b", "#bb4d31", "#506872", "#fbfaf6"
fig = plt.figure(figsize=(12,6.15), facecolor=PAPER)
fig.text(.056,.914,"Horizontal motion can extend beyond the wall",weight="bold",size=22,color=DARK)
fig.text(.056,.849,"Zero-temperature spherical cap     /     B = 1     /     each profile scaled by its own peak",
         size=12.5,color=GRAY)
ax = fig.add_axes([.07,.255,.51,.47], facecolor=PAPER)
tail = fig.add_axes([.687,.255,.264,.47], facecolor=PAPER)
for a in [ax,tail]:
    a.spines[:].set_visible(False)
    a.set_axisbelow(True)
    a.tick_params(colors=GRAY, length=0, pad=6, labelsize=10)
    a.grid(axis="y", lw=.7, color="#d4dcd9")
ax.axvspan(-1,1, color="#d9e9e5", zorder=0)
ax.axhline(0, lw=.8, color=GRAY)
ax.set(xlim=(-2.55,2.55),ylim=(-1.10,1.1))
ax.set_xticks([-2,-1,0,1,2])
ax.set_yticks([-1,-.5,0,.5,1])
tail.set_xscale("log")
tail.set(xlim=(.004,45),ylim=(-.03,1.04))
tail.set_xticks([.01,.1,1,10],["0.01","0.1","1","10"])
tail.minorticks_off()
tail.set_yticks([0,.25,.5,.75,1])
y = np.linspace(-2.55,2.55,5101)
r = np.geomspace(.004,45,1000)
for i, ((p,q),row) in enumerate(CASES.items()):
    color = [BLUE,RUST][i]
    profile, length = wall(row,y)
    ax.plot(y,profile,lw=2.4,c=color)
    tail.plot(r,np.exp(-r/length),lw=2.4,c=color)
    tail.plot(length, np.exp(-1),"o",color=color, ms=7)
    tail.text(length*.66,.205, f"{length:.3g}", color=color, size=11, ha="right", weight="bold")
    fig.text(.078+i*.177,.056,f"Mie {p}–{q}", color=color, weight="bold",size=12)
    print("p q, e-fold distance / half-width",p,q,length)
fig.text(.07,.772,"Displacement across the interface", size=14.2, weight="bold",color=DARK)
fig.text(.687,.772,"Tail / edge displacement",size=14.2,weight="bold",color=DARK)
ax.set_xlabel("Distance from center / wall half-width",labelpad=11,color=GRAY,fontsize=11)
tail.set_xlabel("Distance past edge / half-width",labelpad=11,color=GRAY,fontsize=11)
fig.text(.443,.056,"Shading marks the active wall. Dots mark decay to 1/e of the edge value.",
         color=GRAY,size=10.6)
fig.savefig(Path(__file__).with_name("response.png"),dpi=130)
