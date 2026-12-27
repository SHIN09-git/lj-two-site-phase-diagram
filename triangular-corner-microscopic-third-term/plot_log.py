"""Plot the tiny q=4 table without recomputing any energies."""
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
with (ROOT/"log_comparison.csv").open(encoding="ascii") as f:
    tab = np.array(list(csv.reader(f))[1:],dtype=float)
n,trial,lead,constant,pred,raw,corrected,eff = tab.T
assert np.allclose(pred,lead-constant/np.log(n**.5),rtol=1.e-9)
fig,ax = plt.subplots(figsize=(8.4,4.35))
fig.subplots_adjust(left=.115,bottom=.19,right=.985,top=.79)
fig.text(.053,.925,"The finite part closes most of the gap at q = 4",
         weight="bold",size=15,color="#16364a")
fig.text(.053,.858,r"10–4 potential   /   $M=\sqrt{N}$, $B=1$   /   shift-averaged trial vs. two asymptotic predictions",
         size=10.5,color="#3e5667")
ax.set_xscale("log",base=2)
ax.set_yscale("log")
ax.set_ylim(.00072,58)
ax.set_xlim(.78*n[0],4*n[-1])
ax.grid(axis="y",color="#d6e1e5",lw=.7)
ax.spines[["top","right","left"]].set_visible(False)
ax.spines["bottom"].set_color("#a1aeb4")
ax.set_yticks([.001,.01,.1,1,10],["0.001%","0.01%","0.1%","1%","10%"])
ax.set_xticks(n,[f"{int(k):,}" for k in n])
ax.tick_params(axis="both",which="both",length=0,pad=6,colors="#385468",labelsize=9)
ax.set_xlabel("Periods per side, N",color="#385468",labelpad=8)
for a,caption,color,marker,nb in [
    (raw,"Log term only","#a3482a","o",2),
    (corrected,"With finite part","#007268","s",5)]:
    ax.plot(n,100*a,marker=marker,lw=1.8,ms=6,color=color)
    ax.text(n[-1]*1.16,100*a[-1]*(1.5 if nb==2 else 1.78),f"{caption}\n{100*a[-1]:.{nb}f}%",
            color=color,va="center",size=9.5,weight="bold")
ax.text(n[0],1.72,"Relative excess of the row sum over the prediction",
        color="#4d5f6a",va="center",size=9.6)
fig.savefig(ROOT/"log_comparison.png",dpi=180)
