from sty import *
import numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from an import *
def fig4(zhu):
    U=build(zhu); P=pooled(U); L=sorted(loo(U),key=lambda x:x[1]); n=len(L); mu=np.exp(P['mu']); lo,hi=np.exp(P['dl'])
    NAME={'Prather 2026':'Prather 2026 (2 expts)','Freitas 2024':'de Freitas 2024 (2 expts)','Skerniskyte 2019':'Skerniškytė 2019'}
    H=1.05+0.2*n+0.2+0.8
    fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([1.62/W,1.05/H,3.55/W,(0.2*n+0.2)/H])
    ax.set_xscale('log'); ax.set_xlim(0.85,12.5); ys=np.arange(n)[::-1]; ax.set_ylim(-0.7,n-0.3)
    ax.axvspan(lo,hi,color=SKY,zorder=0); ax.axvline(1,color=SLATE,ls=':',lw=1.0,zorder=1); ax.axvline(mu,color='#b91c1c',ls='--',lw=1.1,zorder=2)
    for y,(p,rr,d0,d1,h0,h1) in zip(ys,L):
        ax.plot([h0,h1],[y,y],color='#94a3b8',lw=3.4,solid_capstyle='butt',zorder=3); ax.plot([d0,d1],[y,y],color=BLUE,lw=1.2,zorder=4); ax.plot(rr,y,'o',color=INK,ms=4.2,zorder=5)
        ax.text(1.04,y,f"{rr:.2f} [{h0:.2f}–{h1:.2f}]",transform=ax.get_yaxis_transform(),va='center',ha='left')
    ax.set_yticks(ys); ax.set_yticklabels([NAME.get(p,p) for p,*_ in L]); ax.tick_params(axis='y',length=0)
    tk=[1,2,3,5,7,10]; ax.xaxis.set_major_locator(FixedLocator(tk)); ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in tk])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel('Pooled RR (DL) after omitting the publication (log scale)',fontweight='bold',color=INK)
    rmin=min(x[1] for x in L); rmax=max(x[1] for x in L); lowh=min(x[4] for x in L)
    fig.text(0.03,1-0.1/H,f"Leave-one-publication-out analysis, {n} publications\nAll {n} iterations remain significant: RR {rmin:.2f}–{rmax:.2f}; lowest HKSJ lower bound {lowh:.2f}",ha='left',va='top',fontweight='bold',color=INK,fontsize=8.5,linespacing=1.25)
    ax.text(1.04,1.012,'RR [HKSJ 95% CI]',transform=ax.transAxes,ha='left',va='bottom',fontweight='bold',color=INK)
    hs=[Patch(fc=SKY,label=f'Full-data Wald 95% CI ({lo:.2f}–{hi:.2f})'),Line2D([0],[0],color='#b91c1c',ls='--',lw=1.1,label=f'Full-data pooled RR = {mu:.2f}'),Line2D([0],[0],color='#94a3b8',lw=3.4,label='HKSJ 95% CI'),Line2D([0],[0],color=BLUE,lw=1.2,label='Wald 95% CI'),Line2D([0],[0],color=SLATE,ls=':',lw=1.0,label='Null (RR = 1)')]
    fig.legend(handles=hs,loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(0.5,0.0))
    return fig
if __name__=='__main__':
    f=fig4(True); print(fonts(f)); print(save(f,'F4_k23',dpi=200)); preview('F4_k23')
