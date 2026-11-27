from sty import *
import numpy as np
from matplotlib.patches import Rectangle, Polygon
from an import *
LABEL={'Singh':'Singh 2017 (rBamA; IN)','Rasooli':'Rasooli 2020 (rOma87; IP)†','Araujo':'Araujo 2021 (IB-rBamA; IP)','Huang15':'Huang 2015 (Trx-OmpW; IP)','Abdollahi':'Abdollahi 2023 (OmpW2; IN)†','Zhu':'Zhu 2025 (rOmpW peptide; IT)',
 'Huang16':'Huang 2016 (Omp22; IP)','Singh16':'Singh 2016 (FilF; IT)','Garg':'Garg 2016 (NucAb; IT)','Skern':'Skerniškytė 2019 (Blp1; IP)','Behrouz':'Behrouz 2024 (FliC-Omp22; IP)','FreitasAg':'de Freitas 2024a (AgNP; IP)','FreitasAlum':'de Freitas 2024b (Alum; IP)',
 'Badmasti':'Badmasti 2015 (AbOmpA/Bap; IP)','Mansouri':'Mansouri 2023 (Oma87/Bap; IP)','Akbari':'Akbari 2022 (BauA/Omp34; IP)','Chaud':'Chaudhuri 2022 (BauA loops; IP)','Qamsari':'Qamsari 2020 (ZnuD loops; IP)','Ren':'Ren 2019 (rMEP; IP)',
 'Hagag':'Hagag 2022 (Wza/YiaD; IP)','Jeffreys':'Jeffreys 2024 (AMEV2; IN)','Prather1':'Prather 2026, exp. 1 (AMEV; IP)','Prather2':'Prather 2026, exp. 2 (AMEV; IP)'}
GROUPS=[('BamA / Oma87 single antigen',['Singh','Rasooli','Araujo']),('OmpW single and epitope constructs',['Huang15','Abdollahi','Zhu']),
 ('Other single outer-membrane and surface antigens',['Huang16','Singh16','Garg','Skern','Behrouz','FreitasAg','FreitasAlum']),('Multi-platform, chimeric and multivalent',['Badmasti','Mansouri','Akbari','Chaud','Qamsari','Ren','Hagag','Jeffreys','Prather1','Prather2'])]
def fig2(zhu,name='Figure_2'):
    U=build(zhu); D={u['exp']:u for u in U}; P=pooled(U); R=pooled(U,True); k=len(U)
    wts={u['exp']:100*w/P['w'].sum() for u,w in zip(U,P['w'])}
    A=sum(u['a'] for u in U); n1=sum(u['n1'] for u in U); C=sum(u['c'] for u in U); n2=sum(u['n2'] for u in U)
    groups=[(t,[e for e in es if e in D]) for t,es in GROUPS]
    RH=0.205; SH=0.215; top=0.66
    nrows=sum(len(e) for _,e in groups); H=top+len(groups)*SH+nrows*RH+0.30+0.30+0.55+0.82
    fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off')
    XL=0.07; XV=2.55; XC=3.46; XW=4.07; F0,F1=4.32,5.72; XR=5.80; lo=np.log(0.2); hi=np.log(400)
    fx=lambda r: F0+(np.log(r)-lo)/(hi-lo)*(F1-F0)
    ax.add_patch(Rectangle((0.02,0.03),W-0.04,0.50,fc=INK,ec='none'))
    hk=dict(color='white',fontweight='bold',va='center',fontsize=8)
    ax.text(XL,0.28,'Experiment (antigen; route)',ha='left',**hk); ax.text(XV,0.28,'Vaccinated\nn/N (%)',ha='center',linespacing=1.05,**hk); ax.text(XC,0.28,'Control\nn/N (%)',ha='center',linespacing=1.05,**hk)
    ax.text(XW,0.28,'Wt\n(%)',ha='center',linespacing=1.05,**hk); ax.text((F0+F1)/2,0.28,'RR, log scale',ha='center',**hk); ax.text(XR,0.28,'RR [95% CI]',ha='left',**hk)
    y=top; rows=[]; ci=0
    for title,es in groups:
        ax.add_patch(Rectangle((0.02,y),W-0.04,SH-0.01,fc='#e8eef7',ec='none',zorder=1)); ax.text(XL,y+SH/2-0.005,title,ha='left',va='center',fontweight='bold',color=INK,fontsize=8,zorder=3); y+=SH
        for e in es:
            if ci%2==1: ax.add_patch(Rectangle((0.02,y),W-0.04,RH,fc='#f8fafc',ec='none',zorder=1))
            rows.append((e,y+RH/2)); ci+=1; y+=RH
    yo=y+0.12; bot=yo+0.27
    ytop=top
    ax.add_patch(Rectangle((fx(np.exp(P['dl'][0])),ytop),fx(np.exp(P['dl'][1]))-fx(np.exp(P['dl'][0])),bot-ytop,fc='#cfe0fa',alpha=0.6,ec='none',zorder=1.5))
    ax.plot([fx(1)]*2,[ytop,bot],color=SLATE,lw=1.0,ls=(0,(4,2)),zorder=2.5); ax.plot([fx(np.exp(P['mu']))]*2,[ytop,bot],color='#b91c1c',lw=1.0,ls=(0,(1,1.6)),zorder=2.6)
    for e,yy in rows:
        u=D[e]; w=wts[e]; rr=np.exp(u['y']); se=u['v']**.5; l=np.exp(u['y']-Z*se); h=np.exp(u['y']+Z*se)
        ax.text(XL+0.05,yy,LABEL[e],ha='left',va='center',zorder=3,color='#111827')
        ax.text(XV,yy,f"{u['a']}/{u['n1']} ({100*u['a']/u['n1']:.1f}%)",ha='center',va='center',zorder=3,color='#111827')
        ax.text(XC,yy,f"{u['c']}/{u['n2']} ({100*u['c']/u['n2']:.1f}%)",ha='center',va='center',zorder=3,color='#111827')
        ax.text(XW,yy,f"{w:.1f}",ha='center',va='center',zorder=3,color='#111827')
        ax.plot([fx(max(l,0.2)),fx(min(h,400))],[yy,yy],color=NAVY,lw=1.1,zorder=3)
        s=(0.045+0.05*np.sqrt(w/46.4))/2
        if u['c']>0: ax.add_patch(matplotlib.patches.Circle((fx(rr),yy),s*1.05,fc=TEAL,ec=INK,lw=0.6,zorder=4))
        else: ax.add_patch(Rectangle((fx(rr)-s,yy-s),2*s,2*s,fc=BLUE,ec=INK,lw=0.6,zorder=4))
        ax.text(XR,yy,f"{rr:.2f} [{l:.2f}, {h:.2f}]",ha='left',va='center',zorder=3,color='#111827')
    ax.plot([0.02,W-0.02],[yo,yo],color=INK,lw=1.0,zorder=3); ax.add_patch(Rectangle((0.02,yo+0.01),W-0.04,0.26,fc='#eaf1fb',ec='none',zorder=1))
    yy=yo+0.14; bk=dict(va='center',fontweight='bold',color=INK,zorder=3)
    ax.text(XL+0.05,yy,f'Overall, random effects (DL), k = {k}',ha='left',**bk); ax.text(XV,yy,f"{A}/{n1} ({100*A/n1:.1f}%)",ha='center',**bk); ax.text(XC,yy,f"{C}/{n2} ({100*C/n2:.1f}%)",ha='center',**bk); ax.text(XW,yy,'100.0',ha='center',**bk)
    mu=np.exp(P['mu']); l=np.exp(P['dl'][0]); h=np.exp(P['dl'][1]); dh=0.07
    ax.add_patch(Polygon([[fx(l),yy],[fx(mu),yy-dh],[fx(h),yy],[fx(mu),yy+dh]],closed=True,fc='#b91c1c',ec=INK,lw=0.6,zorder=4))
    ax.text(XR,yy,f"{mu:.2f} [{l:.2f}, {h:.2f}]",ha='left',color='#b91c1c',fontweight='bold',va='center',zorder=3)
    ya=bot+0.04; ax.plot([F0,F1],[ya,ya],color=INK,lw=0.8)
    for t in (1,5,25,100):
        ax.plot([fx(t)]*2,[ya,ya+0.04],color=INK,lw=0.8); ax.text(fx(t),ya+0.13,f'{t}',ha='center',va='center',color='#111827')
    ax.text(F0,ya+0.30,'← Control',ha='left',va='center',color=INK,fontweight='bold'); ax.text(F1,ya+0.30,'Vaccine →',ha='right',va='center',color=INK,fontweight='bold')
    wte=sum(wts[u['exp']] for u in U if u['c']>0); nec=sum(1 for u in U if u['c']>0)
    fy=ya+0.56; fk=dict(ha='left',va='center',color='#374151')
    L=[f"Heterogeneity: Q = {P['Q']:.2f}, df = {P['df']}, p = {P['pQ']:.2f}; I² = {P['I2']:.1f}%; τ² = {P['tau2']:.3f}. HKSJ 95% CI {np.exp(P['hk'][0]):.2f}–{np.exp(P['hk'][1]):.2f}; 95% PI {np.exp(P['pi'][0]):.2f}–{np.exp(P['pi'][1]):.2f}.",
       f"Risk difference: {100*R['mu']:+.1f} pp (HKSJ 95% CI {100*R['hk'][0]:.1f} to {100*R['hk'][1]:.1f}); I² = {R['I2']:.1f}%. Circles: ec > 0 ({nec} experiments, {wte:.1f}% of weight).",
       "Squares: ec = 0 (+0.5 continuity correction). Marker area is proportional to DL weight.",
       "† Control survival inferred from the stated lethal dose, not printed as a count."]
    for i,t in enumerate(L): ax.text(XL,fy+i*0.19,t,**fk)
    return fig
if __name__=='__main__':
    for z,tag in ((False,'k22'),(True,'k23')):
        f=fig2(z); print(tag,fonts(f)); print(save(f,'F2_'+tag,dpi=200)); preview('F2_'+tag)
