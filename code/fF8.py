from sty import *
import numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
GREY='#94a3b8'
A=[('Benmahmod 2019 (Mansoura, N = 50)',49,50,'EG'),('Alkasaby & Zaki 2017 (Mansoura ICU, N = 280)',268,280,'EG'),('Abozahra 2021 (Alexandria ICU, N = 120)',110,120,'EG'),
('Elkholy 2012 (Cairo ICU, N = 26)',20,26,'EG'),('Fouad 2013 (Cairo/Giza ICU, N = 53)',39,53,'EG'),('El-Masry 2018 (Giza ICU, N = 22)',14,22,'EG'),
('Itani 2023 (Sidon, Lebanon, N = 111)',105,111,'ME'),('Ballouz 2017 (Beirut, Lebanon, N = 90 ep.)',82,90,'ME'),
('Ghaith 2017 (Giza ICU MDR survey, N = 50) ‡',50,50,'MDR'),('Boral 2019 (Türkiye, 10 centers, N = 172) ‡',171,172,'MDR'),('Hafiz 2023 (Albaha ICU, N = 115) ‡',None,115,'MDR'),
('Hassan 2021 (Cairo CRAB, N = 206) *',206,206,'CRAB'),('Abouelfetouh 2019 (Alexandria CRAB, N = 74) *',74,74,'CRAB'),('Abdulzahra 2018 (Cairo CRAB, N = 40) *',40,40,'CRAB'),('Fam, Gamal 2020 (Giza CRAB, N = 17) *',17,17,'CRAB')]
COL={'EG':BLUE,'ME':TEAL,'MDR':ORANGE,'CRAB':GREY}
BMD=[('Fam, Gamal 2020 (Egypt CRAB) †',9,17),('Seleim 2022 (Egypt, clinical)',49,100),('Abdulzahra 2018 (Egypt CRAB)',2,40),('Boral 2019 (Türkiye, multicenter)',2,172)]
MORT=[('Itani 2023 (Lebanon, 30-day) ¶',79,105),('Hafiz 2023 (Saudi ICU, VAP) §',74,100),('Ballouz 2017 (Lebanon, BSI, in-hospital)',54,85),('Boral 2019 (Türkiye ICU)',96,164),('Alotaibi 2021 (Saudi ICU)',80,198)]
def fig8():
    eg=[a for a in A if a[3]=='EG']; k=sum(a[1] for a in eg); n=sum(a[2] for a in eg); pooled=100*k/n; assert (k,n)==(500,551) and round(pooled,1)==90.7
    H=8.75; fig=plt.figure(figsize=(W,H))
    ax=fig.add_axes([3.0/W,5.30/H,3.35/W,3.05/H]); ax.set_xlim(0,100); ax.set_ylim(len(A)-0.5,-0.5)
    for i,(lbl,x,N,g) in enumerate(A):
        p=100*x/N if x is not None else 98.0
        ax.barh(i,p,height=0.68,color=COL[g],edgecolor=INK,lw=0.5,zorder=3,hatch='////' if g=='CRAB' else None)
        ax.text(1.02,i,('~98.0' if x is None else f'{p:.1f}')+'%',transform=ax.get_yaxis_transform(),va='center',ha='left',fontweight='bold',color=INK)
        ax.text(-0.02,i,lbl,transform=ax.get_yaxis_transform(),va='center',ha='right')
    ax.axvline(pooled,color='#b91c1c',ls='--',lw=1.1,zorder=4)
    ax.set_yticks([]); ax.set_xticks([0,20,40,60,80,100]); ax.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel('Carbapenem resistance (%)',fontweight='bold',color=INK)
    fig.text(0.03,1-0.08/H,'A  Carbapenem resistance by sampling frame',fontweight='bold',color=INK,fontsize=8.5,va='top')
    hs=[Patch(fc=BLUE,ec=INK,lw=0.5,label='Unselected, Egypt'),Patch(fc=TEAL,ec=INK,lw=0.5,label='Unselected, Lebanon'),Patch(fc=ORANGE,ec=INK,lw=0.5,label='MDR-defined or outbreak survey ‡'),Patch(fc=GREY,ec=INK,lw=0.5,hatch='////',label='CRAB-preselected *'),
        Line2D([0],[0],color='#b91c1c',ls='--',lw=1.1,label=f'Unselected Egypt, pooled {pooled:.1f}% ({k}/{n})')]
    fig.legend(handles=hs,loc='upper center',bbox_to_anchor=(0.5,4.67/H),ncol=3,frameon=False,columnspacing=1.6,handlelength=1.6)
    # B
    bx=fig.add_axes([3.0/W,1.54/H,3.35/W,2.04/H]); bx.set_xlim(0,100)
    rows=[('h','Reference broth microdilution (BMD) colistin resistance')]+[('b',)+r for r in BMD]+[('s',)]+[('h','Reported all-cause mortality (endpoints differ)')]+[('m',)+r for r in MORT]
    bx.set_ylim(len(rows)-0.5,-0.5)
    for i,r in enumerate(rows):
        if r[0]=='h': bx.text(0.0,i,r[1],transform=bx.get_yaxis_transform(),va='center',ha='left',fontweight='bold',color=INK,zorder=5)
        elif r[0] in 'bm':
            _,lbl,x,N=r; p=100*x/N; c=PURPLE if r[0]=='b' else '#475569'
            bx.barh(i,p,height=0.68,color=c,edgecolor=INK,lw=0.5,zorder=3)
            bx.text(1.02,i,f'{p:.1f}% ({x}/{N})',transform=bx.get_yaxis_transform(),va='center',ha='left',fontweight='bold',color=INK) if False else bx.text(p+1.2,i,f'{p:.1f}% ({x}/{N})',va='center',ha='left',fontweight='bold',color=INK)
            bx.text(-0.02,i,lbl,transform=bx.get_yaxis_transform(),va='center',ha='right')
    bx.set_yticks([]); bx.set_xticks([0,20,40,60,80,100]); ax_grid=bx.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); bx.set_axisbelow(True)
    bx.set_xlabel('Percentage (%)',fontweight='bold',color=INK)
    fig.text(0.03,3.92/H,'B  Reference-method colistin resistance and cohort mortality',fontweight='bold',color=INK,fontsize=8.5,va='top')
    for y,t in (
        (0.92,'† Companion Giza CRAB study (Fam, Mohamed 2020: 9/22, 40.9% BMD) shares 7 whole-genome-matched isolates'),
        (0.77,'  (R2, R11, R13, R14, R18, R41, R45) with Fam, Gamal 2020; excluded from bars to avoid duplication.'),
        (0.58,'¶ Itani: 79/105 (75.2%) retained at 30 days (6 lost leaving against medical advice); 71.2% (79/111) printed in abstract.'),
        (0.41,'§ Hafiz: 74/100 excluding transferred patients; 64.3% (74/115) including transfers.'),
        (0.24,'ep., episodes; BSI, bloodstream infection; VAP, ventilator-associated pneumonia; ICU, intensive care unit.')
    ):
        fig.text(0.03,y/H,t,va='center',color=INK)
    return fig
if __name__=='__main__':
    f=fig8(); print(fonts(f)); print(save(f,'F8',dpi=200)); preview('F8')
