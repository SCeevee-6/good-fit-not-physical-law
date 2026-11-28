
import numpy as np, matplotlib
matplotlib.rcParams.update({"font.size":6.5,"axes.labelsize":6.5,"xtick.labelsize":6,"ytick.labelsize":6})
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import norm, chi2
from numpy.polynomial import chebyshev as C
def T(d,t): return np.cosh(d*np.arccosh(np.maximum(t,1.0)))
def Tinv(d,y): return np.cosh(np.arccosh(np.maximum(y,1.0))/d)
def Kbar(d,t): return 1+2*sum(T_k(k,t)**2 for k in range(1,d+1))
def T_k(k,t): return np.cosh(k*np.arccosh(np.maximum(t,1.0)))
cols={2:"#2c6fb7",3:"#d98a1f",4:"#555555"}
fig,ax=plt.subplots(1,3,figsize=(7.4,2.7),constrained_layout=True)
g=np.linspace(1,2.2,200)
for d in (2,3,4):
    ax[0].plot(g,Kbar(d,g),color=cols[d],lw=1.8)
    ax[0].fill_between(g,T(d,g)**2,(2*d+1)*T(d,g)**2,color=cols[d],alpha=0.13,lw=0)
    ax[0].text(2.22,Kbar(d,np.array([2.2]))[0],f"d = {d}",color=cols[d],va="center",fontsize=6.5)
ax[0].set_yscale("log"); ax[0].set_xlim(1,2.55)
ax[0].set_xlabel("gauge $g$ (1 = edge of the data)")
ax[0].set_ylabel(r"data-normalised variance $\bar K$")
ax[0].set_title("Variance outside the data",loc="left",fontsize=6.5)
z=np.linspace(-6,6,400); sq=np.sqrt(chi2.ppf(0.95,6))
ax[1].plot(z,norm.cdf(z-sq),color="#2c6fb7",lw=1.8,label="certified")
ax[1].plot(z,norm.cdf(-z-sq),color="#d98a1f",lw=1.8,label="refuted")
ax[1].plot(z,1-norm.cdf(z-sq)-norm.cdf(-z-sq),color="#888888",lw=1.4,ls="--",label="undecided")
ax[1].axvline(sq,color="#bbbbbb",lw=0.8); ax[1].axvline(-sq,color="#bbbbbb",lw=0.8)
ax[1].set_xlabel(r"normalised margin $z=\mu/\sqrt{K}$"); ax[1].set_ylabel("probability of the zone")
ax[1].legend(frameon=False,fontsize=6,loc="lower center",bbox_to_anchor=(0.43,0.08)); ax[1].set_title("Zone probabilities are exact",loc="left",fontsize=6.5)
n=np.logspace(1.5,6,300); mu0,sig=0.3,0.05
for d in (2,3,4):
    q=chi2.ppf(0.95,d+1); R=mu0*np.sqrt(n)/(sig*np.sqrt(q))
    lo=Tinv(d,R/np.sqrt(2*d+1)); hi=Tinv(d,R)
    ax[2].plot(n,hi,color=cols[d],lw=1.8); ax[2].plot(n,lo,color=cols[d],lw=1.0,ls=":")
    ax[2].fill_between(n,lo,hi,color=cols[d],alpha=0.13,lw=0)
    ax[2].text(n[-1]*1.2,hi[-1],f"d = {d}",color=cols[d],va="center",fontsize=6.5)
ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlim(30,6e6)
ax[2].set_xlabel("number of data rows n"); ax[2].set_ylabel("median horizon radius (gauge)")
ax[2].set_title("Horizon radius grows like $n^{1/2d}$",loc="left",fontsize=6.5)
for a,l in zip(ax,"abc"):
    a.text(-0.02,1.12,l,transform=a.transAxes,fontweight="bold",fontsize=9)
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
r=fig.canvas.get_renderer()
import matplotlib as mpl
tx=[(t,t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text) if t.get_text().strip() and t.get_visible()]
ov=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(tx) for b,bb in tx[i+1:] if ba.overlaps(bb)]
print("overlaps",ov)
fig.savefig("paper/figures/fig_theory.png",dpi=300)
