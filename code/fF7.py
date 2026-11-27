from sty import *
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
ROWS=[('Solanki & Tiwari, 2018',[2,1,1,1,1,1,0]),('Ahmad et al., 2019',[0,1,1,1,1,1,0]),('Ren et al., 2019',[0,0,0,0,0,0,2]),
('Touhidinia et al., 2021',[0,0,0,1,0,1,0]),('Beiranvand et al., 2021',[0,0,1,0,1,0,0]),('McConnell & Martín-Galiano, 2021',[2,1,1,0,2,0,0]),
('ud-Din et al., 2022',[2,1,1,1,1,1,1]),('Mahapatra et al., 2022',[0,0,0,1,0,1,1]),('Meskini et al., 2022',[2,1,2,0,1,1,0]),
('Akbari et al., 2022',[0,0,2,0,0,1,2]),('Dey et al., 2023',[1,1,0,1,1,1,1]),('Tabibpour et al., 2023',[2,1,1,0,1,1,0]),
('Negahdari et al., 2024',[0,0,0,1,0,1,1]),('Hessami et al., 2024',[0,0,1,1,2,1,0]),('Xu et al., 2024',[0,0,1,1,0,2,1]),
('Sah et al., 2024/2025',[0,0,0,1,0,1,0]),('Jeffreys et al., 2024',[0,0,1,1,1,0,2]),('Ma et al., 2025',[2,1,1,1,1,1,1]),
('Beig et al., 2025',[2,1,1,1,1,1,1]),('Heidarinia et al., 2025',[0,0,1,1,1,1,0]),('Khadka et al., 2026',[1,1,0,1,1,1,0]),('Prather et al., 2026',[0,0,1,1,0,0,2])]
EXPECT=[7,5,2,2,2,6,8,3,7,5,6,6,3,5,5,2,5,8,8,4,5,4]
DOM=['Pan-genome scale (>20 genomes)','Target clinical MDR genomes','Strict β-barrel / ECL excision','Multi-locus regional HLA coverage','Peptide k-mer human proteome screen','AlphaFold2 (>90%) and TLR2/4 docking','Validation depth (MD / in vivo)']
def fig7():
    M=np.array([r[1] for r in ROWS]); tot=M.sum(1); assert list(tot)==EXPECT
    n=len(ROWS); mean=tot.mean(); sd=tot.std(ddof=1); med=np.median(tot); q1,q3=np.percentile(tot,[25,75])
    H=7.0; fig=plt.figure(figsize=(W,H)); top=6.25; ah=4.95
    ax=fig.add_axes([2.05/W,(top-ah)/H,3.25/W,ah/H])
    cm=ListedColormap(['#eef2f7','#93c5fd','#1e3a8a'])
    ax.imshow(M,cmap=cm,vmin=0,vmax=2,aspect='auto')
    ax.set_xticks(np.arange(-.5,7,1),minor=True); ax.set_yticks(np.arange(-.5,n,1),minor=True); ax.grid(which='minor',color='white',lw=1.4); ax.tick_params(which='minor',length=0)
    for i in range(n):
        for j in range(7): ax.text(j,i,str(M[i,j]),ha='center',va='center',color='white' if M[i,j]==2 else INK,fontweight='bold')
    ax.set_yticks(range(n)); ax.set_yticklabels([r[0] for r in ROWS]); ax.xaxis.tick_top(); ax.set_xticks(range(7)); ax.set_xticklabels([f'D{j+1}' for j in range(7)],fontweight='bold',color=INK)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(axis='both',length=0)
    bx=fig.add_axes([5.55/W,(top-ah)/H,1.30/W,ah/H]); bx.set_ylim(n-0.5,-0.5); bx.set_xlim(0,14)
    bx.barh(range(n),tot,height=0.68,color=BLUE,edgecolor=INK,lw=0.5,zorder=3)
    for i,v in enumerate(tot): bx.text(1.06,i,str(v),transform=bx.get_yaxis_transform(),va='center',ha='left',color=INK,fontweight='bold')
    bx.axvline(mean,color='#b91c1c',ls='--',lw=1.1,zorder=4); bx.set_yticks([]); bx.set_xticks([0,7,14]); bx.spines['left'].set_visible(True)
    bx.xaxis.tick_top(); bx.xaxis.set_label_position('top'); bx.set_xlabel('Total score (/14)',fontweight='bold',color=INK,labelpad=6); bx.grid(axis='x',ls=':',color='#cbd5e1',lw=0.7); bx.set_axisbelow(True)
    # legend of scores
    ly=0.30; x0=0.10
    fig.text(x0/W,(ly+0.78)/H,'Score',fontweight='bold',color=INK,va='center')
    for k,(c,t) in enumerate([('#eef2f7','0 = absent'),('#93c5fd','1 = partial'),('#1e3a8a','2 = rigorous')]):
        xx=0.75+k*1.35
        fig.patches.append(Rectangle((xx/W,(ly+0.70)/H),0.17/W,0.17/H,transform=fig.transFigure,fc=c,ec='#94a3b8',lw=0.6))
        fig.text((xx+0.24)/W,(ly+0.785)/H,t,va='center')
    xx=4.85; fig.lines.append(plt.Line2D([xx/W,(xx+0.3)/W],[(ly+0.785)/H]*2,transform=fig.transFigure,color='#b91c1c',ls='--',lw=1.1)); fig.text((xx+0.37)/W,(ly+0.785)/H,f'Mean {mean:.2f}',va='center')
    # domain key (two columns)
    fig.text(x0/W,(ly+0.40)/H,'Domains',fontweight='bold',color=INK,va='center')
    for j,d in enumerate(DOM):
        col,rw=divmod(j,4); fig.text((0.95+col*3.05)/W,(ly+0.40-rw*0.19)/H,f'D{j+1}  {d}',va='center')
    return fig,dict(mean=mean,sd=sd,med=med,q1=q1,q3=q3,lo=tot.min(),hi=tot.max(),n=n)
if __name__=='__main__':
    f,s=fig7(); print(s,fonts(f)); print(save(f,'F7',dpi=200)); preview('F7')
