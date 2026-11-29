from sty import *
import numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from an import *
def fig6(zhu):
    U=build(zhu); P=pooled(U); k=len(U); mu=np.exp(P['mu'])
    H=7.2; fig=plt.figure(figsize=(W,H))
    # ---- A
    ax=fig.add_axes([2.68/W,4.55/H,2.38/W,2.15/H]); ax.set_xscale('log'); ax.set_xlim(0.75,130)
    gs=[];rows=[]
    for r,nm in (('IP','Intraperitoneal (k = %d)'),('IN','Intranasal (k = %d)'),('IT','Intratracheal (k = %d)')):
        us=[u for u in U if u['route']==r]; q=pooled(us); gs.append(q); rows.append((nm%len(us),q))
    Qr=qbetween(gs); ga=[]; arows=[]
    for key,nm in (('Alum','Alum (k = %d)'),('Freund',"Freund's adjuvant (k = %d)"),(('Other','None'),'Other / none (k = %d)')):
        us=[u for u in U if (u['adj'] in key if isinstance(key,tuple) else u['adj']==key)]; q=pooled(us); ga.append(q); arows.append((nm%len(us),q))
    Qa=qbetween(ga)
    ax.set_ylim(7.6,-0.8); ax.axvline(1,color=SLATE,ls=':',lw=1.0,zorder=1); ax.axvline(mu,color='#b91c1c',ls='--',lw=1.1,zorder=2)
    for (nm,q),y in list(zip(rows,[1,2,3]))+list(zip(arows,[5,6,7])):
        ax.plot([np.exp(q['dl'][0]),np.exp(q['dl'][1])],[y,y],color=BLUE,lw=1.5,zorder=3); ax.plot(np.exp(q['mu']),y,'s',color=TEAL,mec=INK,ms=5.2,zorder=4)
        ax.text(-0.04,y,nm,transform=ax.get_yaxis_transform(),ha='right',va='center')
        ax.text(1.04,y,f"{np.exp(q['mu']):.2f} [{np.exp(q['dl'][0]):.2f}–{np.exp(q['dl'][1]):.2f}]",transform=ax.get_yaxis_transform(),ha='left',va='center')
    ax.text(-0.04,0,f"By challenge route (Q = {Qr[0]:.2f}, p = {Qr[2]:.2f})",transform=ax.get_yaxis_transform(),ha='right',va='center',fontweight='bold',color=INK)
    ax.text(-0.04,4,f"By adjuvant class (Q = {Qa[0]:.2f}, p = {Qa[2]:.2f})",transform=ax.get_yaxis_transform(),ha='right',va='center',fontweight='bold',color=INK)
    ax.xaxis.set_major_locator(FixedLocator([1,2,5,10,25,75])); ax.xaxis.set_major_formatter(FixedFormatter(['1','2','5','10','25','75'])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks([]); ax.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel('Subgroup pooled RR [95% Wald CI]',fontweight='bold',color=INK)
    fig.text(0.03,1-0.12/H,'A  Subgroups by challenge route and adjuvant class',fontweight='bold',color=INK,fontsize=8.5,va='top')
    # ---- B
    bx=fig.add_axes([2.68/W,0.95/H,2.38/W,2.75/H]); bx.set_xscale('log'); bx.set_xlim(0.9,40)
    def row(us,kind):
        q=pooled(us); r=pooled(us,True); ci=(np.exp(q['hk'][0]),np.exp(q['hk'][1])) if kind=='hk' else tuple(np.exp(q['dl']))
        return np.exp(q['mu']),ci,100*r['mu']
    pre=['Badmasti','Singh','Rasooli','Araujo','Mansouri','Huang15','Abdollahi','Huang16','Akbari','Chaud','Qamsari','Ren','Hagag','Prather1','Prather2']+(['Zhu'] if zhu else [])
    pr=[u for u in U if u['exp'] in pre]; npre=len({u['pub'] for u in pr})
    fu=[u for u in U if u['exp'] not in ('Rasooli','Mansouri','Abdollahi')]; inf=[u for u in U if u['exp'] not in('Rasooli','Abdollahi')]
    ip=[u for u in U if u['route']=='IP']; ng=[u for u in U if u['exp']!='Garg']; ecp=[u for u in U if u['c']>0]
    mhr,mhc=mh(U); L=loo(U); lmin=min(x[1] for x in L); lmax=max(x[1] for x in L)
    N=lambda us: sum(u['n1']+u['n2'] for u in us)
    items=[(f'Primary, all (k = {k}, N = {N(U)})',*row(U,'hk'),'prim'),(f'Fixed-effect IV (k = {k})',mu,tuple(np.exp(P['dl'])),None,'fe'),
      (f'Omit inferred controls (k = {len(inf)})',*row(inf,'hk'),'sens'),(f'IP challenge only (k = {len(ip)})',*row(ip,'hk'),'sens'),(f'Omit Garg 48-h readout (k = {len(ng)})',*row(ng,'hk'),'sens'),
      (f'Primary-search set (14 + Zhu = {npre} pubs, k = {len(pr)})' if zhu else f'Primary-search set, {npre} pubs (k = {len(pr)})',*row(pr,'hk'),'sens'),(f'Follow-up ≥ 7 days (k = {len(fu)})',*row(fu,'hk'),'sens'),(f'Surviving controls only (k = {len(ecp)})',*row(ecp,'hk'),'sens'),
      (f'Mantel–Haenszel (k = {k})',mhr,mhc,None,'fe'),(f'Leave-one-out range ({len(L)} pubs)',None,(lmin,lmax),None,'loo')]
    nI=len(items); bx.set_ylim(nI-0.4,-0.6)
    bx.axvspan(np.exp(P['hk'][0]),np.exp(P['hk'][1]),color=SKY,zorder=0); bx.axvline(1,color=SLATE,ls=':',lw=1.0); bx.axvline(mu,color='#b91c1c',ls='--',lw=1.1)
    for y,(lbl,pt,ci,rd,kind) in enumerate(items):
        if kind=='loo':
            bx.plot(ci,[y,y],color=ORANGE,lw=1.5,zorder=3); bx.plot(ci,[y,y],'^',color=ORANGE,ms=4.6,mec=INK,mew=0.4,zorder=4); txt=f'{ci[0]:.2f} to {ci[1]:.2f}'
        else:
            col='#b91c1c' if kind=='prim' else NAVY; bx.plot(ci,[y,y],color=col,lw=1.5,zorder=3); bx.plot(pt,y,'D' if kind=='prim' else 'o',color=col,ms=5,mec=INK,mew=0.4,zorder=4)
            txt=f'{pt:.2f} [{ci[0]:.2f}–{ci[1]:.2f}]'+(f' {rd:+.1f} pp' if rd is not None else '')
        bx.text(1.04,y,txt,transform=bx.get_yaxis_transform(),va='center',ha='left'); bx.text(-0.04,y,lbl,transform=bx.get_yaxis_transform(),ha='right',va='center')
    tk=[1,2,round(mu,2),6,10,20]; bx.xaxis.set_major_locator(FixedLocator([1,2,5,10,20])); bx.xaxis.set_major_formatter(FixedFormatter(['1','2','5','10','20'])); bx.xaxis.set_minor_formatter(NullFormatter())
    bx.set_yticks([]); bx.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); bx.set_axisbelow(True)
    bx.set_xlabel('Pooled RR [95% HKSJ or Wald CI]',fontweight='bold',color=INK)
    fig.text(0.03,3.98/H,'B  Sensitivity analyses (risk difference in pp where applicable)',fontweight='bold',color=INK,fontsize=8.5,va='top')
    hs=[Patch(fc=SKY,label=f"Primary HKSJ 95% CI ({np.exp(P['hk'][0]):.2f}–{np.exp(P['hk'][1]):.2f})"),Line2D([0],[0],color='#b91c1c',ls='--',lw=1.1,label=f'Primary pooled RR = {mu:.2f}')]
    fig.legend(handles=hs,loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(0.45,0.0))
    return fig,items,Qr,Qa
if __name__=='__main__':
    f,it,Qr,Qa=fig6(True); print(fonts(f)); print(save(f,'F6_k23',dpi=200)); preview('F6_k23'); print([(i[0],round(i[1],2) if i[1] else None,i[2]) for i in it],Qr,Qa)
