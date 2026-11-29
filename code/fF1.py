from sty import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
HDR=INK
def fig1(new=True):
    nex=7; ntot=76
    fig=plt.figure(figsize=(W,12)); rend=fig.canvas.get_renderer()
    def tw(s,bold=False):
        t=fig.text(0,0,s,fontsize=8,fontweight='bold' if bold else 'normal'); w=t.get_window_extent(rend).width/fig.dpi; t.remove(); return w
    def wrap(par,maxw,hang=0.0):
        words=par.split(' '); lines=[]; cur=''
        for w_ in words:
            trial=(cur+' '+w_).strip()
            if tw(trial)<=maxw-(hang if lines else 0): cur=trial
            else: lines.append(cur); cur=w_
        lines.append(cur); return lines
    PITCH=0.152; HH=0.27
    def prep(title,pars,w,bullets=False,center=True):
        inner=w-0.22; out=[]
        for p in pars:
            p=p.replace('n = ','n\u00a0=\u00a0').replace('k = ','k\u00a0=\u00a0').replace('N = ','N\u00a0=\u00a0')
            if bullets and p.startswith('• '):
                ls=wrap(p[2:],inner-0.12,0.0); out.append(('• '+ls[0],'b0')); out+= [(l,'b1') for l in ls[1:]]
            else: out+= [(l,'c') for l in wrap(p,inner)]
        return dict(title=title,lines=out,w=w,h=HH+0.14+len(out)*PITCH)
    LX,LW,RX,RW=0.40,2.92,3.58,3.45
    rows=[]
    def row(L,R): rows.append((L,R))
    row(prep('Primary databases and search engines',['PubMed / MEDLINE (2000–2026): n = 273','Consensus AI corpus: n = 112','Total primary records retrieved: n = 385'],LW),
        prep('Duplicates removed before screening',['Cross-database automated and manual deduplication removed n = 147','(385 retrieved → 238 unique records)'],RW))
    row(prep('Title and abstract screening (PICOS)',['Unique records screened against the three-track PICOS criteria: n = 238'],LW),
        prep('Excluded at title/abstract stage (n = 134)',['• Off-topic species, reviews, or non-vaccine AMR','• Non-ICU or non-MENA surveillance surveys','• Pure diagnostics without cohort resistance data'],RW,True))
    row(prep('Full-text reports assessed for eligibility',['Primary full-text articles evaluated: n = 104','Initial three-track candidate pool: n = 58 (before the strict full-text survival-count audit)'],LW),
        prep('Primary full-text exclusions (n = 46)',['• Whole-cell, live-attenuated, or lpxD bacterins (n = 14)','• Passive mAb or IgY only, without an active arm (n = 11)','• Pure docking (n = 9); non-ICU AMR (n = 11); carrier (n = 1)'],RW,True))
    row(prep('Full-text count audit and deep search (Nov 2026)',[f'• Re-examined 8 initial Track 1 candidates in the 58 pool: {nex} removed permanently (Table S2) and 1 reinstated (Zhu 2025 once peer-reviewed replaced preprint; net\u00a0−{nex})','• Deep search (Undermind) added +5 Track 1 publications (Jeffreys 2024 already in the 58 via Track 2)','• Net corpus: 58\u00a0−\u00a0{0}\u00a0+\u00a05\u00a0=\u00a056 unique publications'.format(nex)],LW,True),
        prep(f'Cataloged survival exclusions (Table S2: n = {ntot})',[f'• {nex} permanent Track 1 audit exclusions (curve or % only, OMV, non-active)','• 28 supplementary protein survival reports lacking x/n','• 25 non-protein platforms (OMV, DNA, mRNA, conjugate, whole-cell)','• 16 non-survival (CFU, passive, or immunogenicity only)'],RW,True))
    TW=2.07
    t1=['21 publications; k = 23 experiments','50 active arms; 31 platform units','N = 598 mice','402 vaccinated, 196 control','RR = 3.79 [2.69–5.34], p < 0.0001']
    tr=[prep('Track 1: murine survival',t1,TW),prep('Track 2: in silico MEVCs',['k = 22 computational pipelines','7-domain quality rubric (0–14 points)','Mean 4.91 ± 2.00 / 14 (range 2–8)','90.9% lacked rigorous k-mer screening'],TW),
        prep('Track 3: ICU epidemiology',['k = 17 Egypt and MENA cohorts','1,724 analyzed isolates or episodes','Unselected Egypt carbapenem resistance: 90.7%','Reference-BMD colistin resistance: 1.2%–52.9%'],TW)]
    th=max(t['h'] for t in tr)
    GAP=0.26; TOP=0.12; MINH=1.0
    ys=[]; y=TOP; hs=[]
    for L,R in rows:
        h=max(L['h'],R['h'],MINH); ys.append(y); hs.append(h); y+=h+GAP
    banner_y=y; BH=0.36; y+=BH+0.24; tracks_y=y; y+=th; Hfig=y+0.10
    fig.set_size_inches(W,Hfig); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(Hfig,0); ax.axis('off')
    def rbox(x,y,w,h,fc,ec,lw=0.8,r=0.07):
        ax.add_patch(FancyBboxPatch((x+r,y+r),w-2*r,h-2*r,boxstyle=f'round,pad={r},rounding_size={r}',fc=fc,ec=ec,lw=lw,zorder=1))
    def box(x,y,h,d,hc,bc):
        w=d['w']; rbox(x,y,w,h,bc,'#94a3b8')
        ax.add_patch(FancyBboxPatch((x+0.07,y+0.07),w-0.14,HH-0.14,boxstyle='round,pad=0.07,rounding_size=0.07',fc=hc,ec=hc,lw=0.5,zorder=2))
        ax.add_patch(Rectangle((x+0.01,y+HH-0.08),w-0.02,0.08,fc=hc,ec='none',zorder=2))
        ax.text(x+w/2,y+HH/2+0.005,d['title'],ha='center',va='center',color='white',fontweight='bold',zorder=3)
        n=len(d['lines']); top=y+HH+(h-HH-n*PITCH)/2+PITCH/2
        for i,(l,k) in enumerate(d['lines']):
            if k=='c': ax.text(x+w/2,top+i*PITCH,l,ha='center',va='center',color='#1e293b',zorder=3)
            else: ax.text(x+0.12+(0.0 if k=='b0' else 0.12),top+i*PITCH,l,ha='left',va='center',color='#1e293b',zorder=3)
    def arr(x1,y1,x2,y2): ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=9,lw=1.2,color='#334155',shrinkA=0,shrinkB=0,zorder=4))
    side_c=['#1e3a8a','#0f766e','#b45309','#9a3412']; side_t=['IDENTIFICATION','SCREENING','ELIGIBILITY','VERIFICATION']
    hcL=['#1e3a8a','#0f766e','#b45309','#9a3412']; bcL=['#f8fafc','#f0fdfa','#fffbeb','#fff7ed']
    for i,((L,R),y0,h) in enumerate(zip(rows,ys,hs)):
        rbox(0.04,y0,0.28,h,side_c[i],side_c[i],lw=0); ax.text(0.18,y0+h/2,side_t[i],rotation=90,ha='center',va='center',color='white',fontweight='bold',zorder=3)
        box(LX,y0,h,L,hcL[i],bcL[i]); box(RX,y0,h,R,'#475569' if i==0 else '#64748b','#f8fafc')
        arr(LX+LW+0.02,y0+h/2,RX-0.02,y0+h/2)
        if i<len(rows)-1: arr(LX+LW/2,y0+h+0.02,LX+LW/2,ys[i+1]-0.02)
    arr(LX+LW/2,ys[-1]+hs[-1]+0.02,LX+LW/2,banner_y-0.02) if False else None
    # included band
    inc_h=(tracks_y+th)-banner_y; rbox(0.04,banner_y,0.28,inc_h,HDR,HDR,lw=0); ax.text(0.18,banner_y+inc_h/2,'INCLUDED',rotation=90,ha='center',va='center',color='white',fontweight='bold',zorder=3)
    rbox(LX,banner_y,7.03-LX,BH,HDR,HDR,lw=0)
    ax.text(LX+(7.03-LX)/2,banner_y+BH/2,'Final included corpus: 56 unique publications (4 shared by Track 1 and Track 2)',ha='center',va='center',color='white',fontweight='bold',zorder=3)
    arr(LX+LW/2,ys[-1]+hs[-1]+0.02,LX+LW/2,banner_y-0.02)
    xs=[LX+k*(TW+0.21) for k in range(3)]
    cols=[('#1d4ed8','#eff6ff'),('#0f766e','#f0fdfa'),('#b91c1c','#fef2f2')]
    for x,t,(hc,bc) in zip(xs,tr,cols):
        arr(x+TW/2,banner_y+BH+0.02,x+TW/2,tracks_y-0.02); box(x,tracks_y,th,t,hc,bc)
    return fig,dict(H=Hfig)
if __name__=='__main__':
    f,i=fig1(); print(i,fonts(f)); print(save(f,'F1',dpi=200)); preview('F1',w=1500)
