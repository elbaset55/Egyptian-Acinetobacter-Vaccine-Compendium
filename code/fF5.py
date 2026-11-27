from sty import *
import numpy as np
from scipy import stats as st
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from an import *
def fig5(zhu):
    U=build(zhu); P=pooled(U); k=len(U)
    y=np.array([u['y'] for u in U]); se=np.array([u['v'] for u in U])**.5; ec=np.array([u['c']>0 for u in U])
    a,sei,pe=egger(U); sl=st.linregress(1/se,y/se); mu=P['mu']
    H=7.9; fig=plt.figure(figsize=(W,H))
    ax=fig.add_axes([0.75/W,4.75/H,4.0/W,2.85/H]); ax.set_xlim(-1.8,4.5); ax.set_ylim(1.6,0)
    ses=np.array([0,1.6]); ax.fill_betweenx(ses,mu-1.96*ses,mu+1.96*ses,color='#eff6ff',zorder=0); ax.plot(mu-1.96*ses,ses,color='#93c5fd',lw=1.0,zorder=1); ax.plot(mu+1.96*ses,ses,color='#93c5fd',lw=1.0,zorder=1)
    ax.axvline(0,color=SLATE,ls=':',lw=1.0,zorder=1); ax.axvline(mu,color='#b91c1c',ls='--',lw=1.2,zorder=2)
    s0=np.array([se.min()-0.04,se.max()+0.06]); ax.plot(sl.slope+a*s0,s0,color='#d97706',lw=1.6,ls='-.',zorder=3)
    ax.scatter(y[~ec],se[~ec],s=26,c=BLUE,edgecolor=INK,lw=0.6,zorder=4,marker='s'); ax.scatter(y[ec],se[ec],s=34,c=TEAL,edgecolor=INK,lw=0.6,zorder=4,marker='o')
    ax.set_xlabel('ln(RR)',fontweight='bold',color=INK); ax.set_ylabel('SE of ln(RR), inverted',fontweight='bold',color=INK)
    pt='p < 0.0001' if pe<1e-4 else f'p = {pe:.4f}'
    fig.text(0.03,1-0.12/H,f"A  Funnel plot and Egger test (k = {k} experiments)",fontweight='bold',color=INK,fontsize=8.5,va='top')
    hs=[Patch(fc='#eff6ff',ec='#93c5fd',label='Pseudo 95% limits'),Line2D([0],[0],color='#b91c1c',ls='--',lw=1.2,label=f'Pooled ln(RR) = {mu:.2f}'),Line2D([0],[0],color=SLATE,ls=':',lw=1.0,label='Null, ln(RR) = 0'),
        Line2D([0],[0],color='#d97706',ls='-.',lw=1.6,label='Egger regression'),Line2D([0],[0],marker='s',color='w',mfc=BLUE,mec=INK,ms=5,label=f'ec = 0 (+0.5 correction), k = {int((~ec).sum())}'),Line2D([0],[0],marker='o',color='w',mfc=TEAL,mec=INK,ms=5.5,label=f'ec > 0, k = {int(ec.sum())}')]
    ax.legend(handles=hs,loc='center left',bbox_to_anchor=(1.03,0.55),frameon=False,fontsize=8)
    fig.text(4.95/W,4.75/H+0.02,f"Egger intercept {a:.2f}\n(SE {sei:.2f}, {pt})",fontsize=8,va='bottom',color='#111827')
    n1=15 if zhu else 14; n2=21 if zhu else 20
    rows=[('Mouse strain and sex stated',n1,n1,0),('Follow-up duration stated',n2,n2-1,0),('Ethics committee approval',n2,n2-2,0),('Mouse age stated',n1,n1-2,0),('Ethics protocol number stated',n2,12 if zhu else 11,0),
          ('Humane endpoints described',n1,3,0),('Random allocation mentioned*',n2,3 if zhu else 2,0),('Blinded histopathology assessment',n2,2,0),('Random outcome selection',n1,1,0),
          ('Attrition / group-n consistency',n1,0,4 if zhu else 3),('Allocation concealment',n2,0,0),('Caregiver / investigator blinding',n2,0,0),('Random housing / baseline / power',n1,0,0)]
    bx=fig.add_axes([2.95/W,0.95/H,4.0/W,2.75/H]); nr=len(rows)
    for i,(lab,n,rep,red) in enumerate(rows):
        pr=100*rep/n; pred=100*red/n
        bx.barh(i,pr,height=0.66,color='#2563eb',edgecolor=INK,lw=0.6,zorder=3)
        bx.barh(i,100-pr-pred,left=pr,height=0.66,color='#fde68a',edgecolor=INK,lw=0.6,zorder=3)
        if red: bx.barh(i,pred,left=100-pred,height=0.66,color='#7c3aed',edgecolor=INK,lw=0.6,zorder=3,hatch='///')
    bx.set_yticks(range(nr)); bx.set_yticklabels([f"{l} (n = {n})" for l,n,_,_ in rows]); bx.invert_yaxis(); bx.set_xlim(0,100); bx.set_ylim(nr-0.4,-0.6); bx.tick_params(axis='y',length=0)
    bx.set_xlabel('Appraised publications (%)',fontweight='bold',color=INK)
    fig.text(0.03,4.02/H,f"B  SYRCLE risk-of-bias and reporting audit (*sequence-generation method reported in 0 of {n2})",fontweight='bold',color=INK,fontsize=8.5,va='top')
    hs=[Patch(fc='#2563eb',ec=INK,label='Explicitly reported'),Patch(fc='#fde68a',ec=INK,label='Unclear / not stated'),Patch(fc='#7c3aed',ec=INK,hatch='///',label='Unexplained group-n discrepancy')]
    fig.legend(handles=hs,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(0.5,0.0),fontsize=8,columnspacing=1.2,handlelength=1.4)
    return fig
if __name__=='__main__':
    f=fig5(True); print(fonts(f)); print(save(f,'F5_k23',dpi=200)); preview('F5_k23')
