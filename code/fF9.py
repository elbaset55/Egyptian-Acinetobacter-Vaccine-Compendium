from sty import *
import numpy as np
from matplotlib.patches import Patch
DATA=[('OmpA / Omp38',3,9),('BamA / Oma87',5,4),('Omp34 / CarO / Omp33-36',1,8),('NucAb',4,4),('BauA',3,3),('TonB / TonB-rec.',2,4),('Bap / Blp1 / Blp2',4,1),('ZnuD',3,2),('FilF',2,3),('OmpW',3,2),('Omp22',2,1),('LptD / LptE',0,2),('OmpK',0,2)]
BMD=[('Fam, Gamal 2020 (Egypt, Giza CRAB)',9,17),('Seleim 2022 (Egypt, Cairo, 65% ICU)',49,100),('Abdulzahra 2018 (Egypt, Cairo CRAB)',2,40),('Boral 2019 (Türkiye, 10-center MDR)',2,172)]
NON=[('Hafiz 2023 (Saudi ICU; disk / BD Phoenix)',15.0,None,115),('El-Masry 2018 (Egypt ICU; VITEK-2 / disk)',None,1,22),('Alkasaby & Zaki 2017 (Egypt ICU; E-test)',None,9,280),('Itani 2023 (Lebanon; disk diffusion)',None,0,111),('Benmahmod 2019 (Egypt; disk diffusion)',None,0,50),('Fouad 2013 (Egypt CRAB; method NR)',None,0,39)]
def fig9(t1=21,t2=22):
    H=8.85; fig=plt.figure(figsize=(W,H))
    ax=fig.add_axes([1.95/W,4.90/H,4.6/W,3.45/H]); n=len(DATA); ax.set_ylim(n-0.5,-0.5); ax.set_xlim(0,10.5); h=0.36
    for i,(nm,a,b) in enumerate(DATA):
        ax.barh(i-h/2-0.01,a,height=h,color=BLUE,edgecolor=INK,lw=0.5,zorder=3); ax.barh(i+h/2+0.01,b,height=h,color=TEAL,edgecolor=INK,lw=0.5,zorder=3,hatch='\\\\\\\\')
        ax.text(a+0.12,i-h/2-0.01,str(a),va='center',ha='left',fontweight='bold',color=INK); ax.text(b+0.12,i+h/2+0.01,str(b),va='center',ha='left',fontweight='bold',color=INK)
        ax.text(-0.015,i,nm,transform=ax.get_yaxis_transform(),va='center',ha='right',fontweight='bold',color=INK)
    ax.set_yticks([]); ax.set_xticks(range(0,11,2)); ax.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel('Number of included publications evaluating the target',fontweight='bold',color=INK)
    fig.text(0.03,1-0.08/H,'A  Candidate antigen representation across Tracks 1 and 2',fontweight='bold',color=INK,fontsize=8.5,va='top')
    fig.text(0.03,1-0.28/H,'Counts reflect monovalent targets and constituent antigens/peptides inside multivalent constructs',color=INK,fontsize=8,va='top')
    fig.legend(handles=[Patch(fc=BLUE,ec=INK,lw=0.5,label=f'Track 1: in vivo survival ({t1} publications)'),Patch(fc=TEAL,ec=INK,lw=0.5,hatch='\\\\\\\\',label=f'Track 2: in silico MEVC ({t2} publications)')],loc='upper center',bbox_to_anchor=(0.5,4.46/H),ncol=2,frameon=False,columnspacing=1.5)
    fig.text(0.03,4.08/H,'Note: BamA/Oma87 has k = 4 subgroup units in Table 2 plus pBamA in Prather 2026 (rAMEV1) = 5 publications; OmpA/Omp38 = 3.',va='center',color=INK)
    # B
    bx=fig.add_axes([3.0/W,0.95/H,3.1/W,2.55/H]); bx.set_xlim(0,60)
    rows=[('h','Reference ISO 20776-1 broth microdilution (BMD)')]+[('b',)+r for r in BMD]+[('s',)]+[('h','Non-reference or unresolved methods (not comparable to BMD)')]+[('n',)+r for r in NON]
    bx.set_ylim(len(rows)-0.5,-0.5)
    for i,r in enumerate(rows):
        if r[0]=='h': bx.text(0.0,i,r[1],transform=bx.get_yaxis_transform(),va='center',ha='left',fontweight='bold',color=INK,zorder=5); continue
        if r[0]=='s': continue
        if r[0]=='b': _,l,x,N=r; p=100*x/N; col=PURPLE; txt=f'{p:.1f}% ({x}/{N})'; hat=None
        else:
            _,l,p,x,N=r; 
            if x is not None: p=100*x/N; txt=f'{p:.1f}% ({x}/{N})'
            else: txt=f'{p:.1f}% (N = {N}; n NR)'
            col=ORANGE; hat='////'
        bx.barh(i,max(p,0.35),height=0.68,color=col,edgecolor=INK,lw=0.5,zorder=3,hatch=hat); bx.text(p+1.0 if p>0.35 else 1.6,i,txt,va='center',ha='left',fontweight='bold',color=INK)
        bx.text(-0.02,i,l,transform=bx.get_yaxis_transform(),va='center',ha='right')
    bx.set_yticks([]); bx.set_xticks(range(0,61,10)); bx.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); bx.set_axisbelow(True)
    bx.set_xlabel('Reported colistin resistance (%)',fontweight='bold',color=INK)
    fig.text(0.03,3.76/H,'B  Colistin resistance in Track 3 cohorts by susceptibility-testing method',fontweight='bold',color=INK,fontsize=8.5,va='top')
    fig.text(0.03,0.40/H,'CRAB, carbapenem-resistant A. baumannii; MDR, multidrug-resistant; NR, not reported; ICU, intensive care unit.',va='center',color=INK)
    fig.text(0.03,0.18/H,'A bar of minimum width marks a resistance rate of 0.0%.',va='center',color=INK)
    return fig
if __name__=='__main__':
    f=fig9(); print(fonts(f)); print(save(f,'F9',dpi=200)); preview('F9')
