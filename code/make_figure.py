"""Illustrate two-dimensional fixed-tip layers on one seeded flat sprinkling."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
from math import comb
from pathlib import Path
rng = np.random.default_rng(829)
points = rng.random((rng.poisson(180), 2))
ranks = np.array([np.sum(np.all(points < point, axis=1)) for point in points])
fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.15), layout="constrained")
muted="#bfc3c1"
for ax in axes:
    ax.set(xlim=(-.025,1.02),ylim=(-.025,1.02),aspect="equal",xlabel="Null coordinate  $u$",ylabel="$v$")
    ax.set_xticks([0,.5,1]); ax.set_yticks([0,.5,1])
    ax.spines[['top','right']].set_visible(False)
    ax.scatter(*points.T,s=8,c=muted,alpha=.58,linewidths=0)
    ax.scatter(0,0,marker="D",color="#172745",s=28,zorder=8,clip_on=False)
for i,c,mark in [(0,"#aa4050","o"),(1,"#006d70","s"),(2,"#83521c","^")]:
    axes[0].scatter(*points[ranks==i].T,c=c,marker=mark,s=23,label=f"$r={i}$")
axes[0].legend(loc="upper right",frameon=False,fontsize=8)
axes[0].set_title("Three unsmeared layers",fontsize=11)
p=.18
scores=np.array([sum(c*comb(int(r),k)*p**k*(1-p)**(int(r)-k)
                     for k,c in enumerate([1,-2,1]) if k<=r) for r in ranks])
cmap=LinearSegmentedColormap.from_list("weight",["#00716b","#ece8de","#9b374e"])
idx=np.argsort(np.abs(scores))
s=axes[1].scatter(*points[idx].T,s=11+19*np.abs(scores[idx]),c=scores[idx],
                   cmap=cmap,norm=TwoSlopeNorm(0,-.3,1),linewidths=0)
axes[1].set_title("Smoothed weights,  $p=0.18$",fontsize=11)
fig.colorbar(s,ax=axes[1],shrink=.75,ticks=[-.3,0,.5,1],label="$f_p(r)$")
fig.savefig(Path(__file__).with_name("layers.pdf"),bbox_inches="tight")
