from sty import *
import numpy as np, collections
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from an import *
def fig3(zhu):
    U=build(zhu); V=platform_units(U); g=collections.OrderedDict()
    for x in V: g.setdefault(x['sub'],[]).append(x)
    def stat(s):
        xs=g[s]; a=sum(x['a'] for x in xs); n=sum(x['n1'] for x in xs)
        if len(xs)>1:
            q=pool([x['y'] for x in xs],[x['v'] for x in xs]); rr=np.exp(q['mu']); lo,hi=np.exp(q['dl'])
        else:
            x=xs[0]; rr=np.exp(x['y']); lo=np.exp(x['y']-Z*x['v']**.5); hi=np.exp(x['y']+Z*x['v']**.5)
        return dict(a=a,n=n,rr=rr,lo=lo,hi=hi,units=len(xs),arms=sum(x['arms'] for x in xs))
    order=[(S5,'Multivalent / chimeric','#0f766e'),(S2,'BamA / Oma87','#1d4ed8'),(S3,'OmpW constructs','#2563eb'),(S1,'OmpA','#d97706'),(S4,'Other single antigens','#475569')]
    gs=[pool([x['y'] for x in g[k]],[x['v'] for x in g[k]]) for k,_,_ in order if len(g[k])>1]; Qb,dfb,pb=qbetween(gs)
    tot=100*sum(u['a'] for u in U)/sum(u['n1'] for u in U)
    H=7.55; fig=plt.figure(figsize=(W,H))
    ax=fig.add_axes([1.95/W,4.78/H,5.0/W,2.35/H]); ax.set_xlim(0,150); ys=np.arange(5)[::-1]; ax.set_ylim(-0.55,4.55)
    hatch={S5:None,S2:None,S3:'///',S1:'xx',S4:'..'}
    for y,(k,nm,col) in zip(ys,order):
        st=stat(k); pct=100*st['a']/st['n']
        ax.barh(y,pct,height=0.66,color=col,edgecolor=INK,lw=0.7,zorder=3)
        ax.text(pct+2,y+0.17,f"{pct:.1f}% ({st['a']}/{st['n']})",fontsize=8,fontweight='bold',va='center',zorder=6,bbox=dict(fc='white',ec='none',pad=0.5,alpha=0.9))
        ax.text(pct+2,y-0.17,f"RR {st['rr']:.2f} [{st['lo']:.2f}–{st['hi']:.2f}]",fontsize=8,va='center',zorder=6,bbox=dict(fc='white',ec='none',pad=0.5,alpha=0.9))
    ax.set_yticks(ys); ax.set_yticklabels([f"{nm}\nk = {stat(k)['units']}, {stat(k)['arms']} arm{'s' if stat(k)['arms']>1 else ''}" for k,nm,_ in order],fontweight='bold',color=INK,linespacing=1.15)
    ax.axvline(tot,color='#b91c1c',ls='--',lw=1.2,zorder=5)
    ax.set_xlabel('Pooled vaccinated survival (%)',fontweight='bold',color=INK); ax.set_xticks([0,20,40,60,80,100]); ax.grid(axis='x',ls=':',color='#cbd5e1',zorder=0)
    ax.set_title(f"A  Antigen-platform subgroups ({len(V)} units, {sum(x['arms'] for x in V)} arms)\nBetween-platform Q = {Qb:.2f}, df = {dfb}, p = {pb:.2f} (excluding OmpA, k = 1)",fontweight='bold',color=INK,fontsize=8.5,loc='left',x=-0.385)
    ax.legend(handles=[Line2D([0],[0],color='#b91c1c',ls='--',lw=1.2,label=f'Overall vaccinated survival ({tot:.1f}%)')],loc='upper center',frameon=False,bbox_to_anchor=(0.45,-0.27))
    bx=fig.add_axes([0.62/W,0.78/H,6.4/W,2.5/H])
    data=[('Badmasti 2015\nAbOmpA+Bap',(7,7),(5,7),(3,7)),('Akbari 2022\nBauA+Omp34',(5,7),(3,7),(3,7)),('Qamsari 2020\n4-loop ZnuD',(8,8),(5,8),(2,6)),('Hagag 2022\nWza+YiaD',(10,10),(7,10),(6,10)),
          ('Mansouri 2023\nOma87+Bap',(14,14),(14,14),(14,14)),('Chaudhuri 2022\nMulti-loop BauA',(5,6),(6,6),(3,6)),('Behrouz 2024*\nFliC–Omp22',(6,8),(3,8),None)]
    cols=['#0f766e','#3b82f6','#cbd5e1']; hs=[None,'///',None]; w=0.27
    for i,(lab,m,b,l) in enumerate(data):
        for j,v in enumerate((m,b,l)):
            if v is None: continue
            p=100*v[0]/v[1]; x=i+(j-1)*w
            bx.bar(x,p,width=w,color=cols[j],edgecolor=INK,lw=0.7,zorder=3,hatch=['','///','\\\\'][j])
            if lab.startswith('Mansouri'): continue
            bx.text(x,p+2,f"{v[0]}/{v[1]}",ha='center',va='bottom',fontsize=8,fontweight='bold' if j==0 else 'normal',color='#111827')
    bx.text(4,103.5,'all arms 14/14',ha='center',va='bottom',fontweight='bold')
    bx.set_xticks(range(len(data))); bx.set_xticklabels([d[0] for d in data],linespacing=1.1)
    bx.set_ylim(0,132); bx.set_yticks(range(0,101,20)); bx.set_ylabel('Survival (%)',fontweight='bold',color=INK); bx.grid(axis='y',ls=':',color='#cbd5e1',zorder=0)
    bx.set_title("B  Matched within-study comparisons (5–14 mice per arm)\n*Behrouz: FliC carrier protein; multivalent higher in 4 of 6 multi-antigen studies",fontweight='bold',color=INK,fontsize=8.5,loc='left')
    bx.legend(handles=[Patch(fc=c,ec=INK,hatch=h_,label=l) for c,h_,l in zip(cols,['','///','\\\\'],['Multivalent / fusion','Best single arm','Lowest single arm'])],loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(0.5,1.0))
    return fig
if __name__=='__main__':
    f=fig3(True); print(fonts(f)); print(save(f,'F3_k23',dpi=200)); preview('F3_k23')
