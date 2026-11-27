import sys, numpy as np
from an import *
def run(zhu):
    U=build(zhu); k=len(U)
    out={}
    a=sum(u['a'] for u in U); n1=sum(u['n1'] for u in U); c=sum(u['c'] for u in U); n2=sum(u['n2'] for u in U)
    print(f"k={k} pubs={len({u['pub'] for u in U})} vacc {a}/{n1} {100*a/n1:.2f}% ctrl {c}/{n2} {100*c/n2:.2f}% N={n1+n2}")
    P=pooled(U); R=pooled(U,True)
    print(f"RR {np.exp(P['mu']):.3f} DL[{np.exp(P['dl'][0]):.3f},{np.exp(P['dl'][1]):.3f}] z={P['mu']/P['se']:.3f} pz={P['p_z']:.2e} HK[{np.exp(P['hk'][0]):.3f},{np.exp(P['hk'][1]):.3f}] t={P['t']:.3f} df={P['df']} p_hk={P['p_hk']:.2e} qh={P['qh']:.3f}")
    print(f"Q={P['Q']:.3f} df={P['df']} p={P['pQ']:.4f} I2={P['I2']:.2f} tau2={P['tau2']:.4f} PI[{np.exp(P['pi'][0]):.3f},{np.exp(P['pi'][1]):.3f}]")
    print(f"RD {100*R['mu']:.3f} DL[{100*R['dl'][0]:.3f},{100*R['dl'][1]:.3f}] HK[{100*R['hk'][0]:.3f},{100*R['hk'][1]:.3f}] PI[{100*R['pi'][0]:.3f},{100*R['pi'][1]:.3f}] Q={R['Q']:.3f} p={R['pQ']:.5f} I2={R['I2']:.2f} tau2={R['tau2']:.4f}")
    rawrd=[u['a']/u['n1']-u['c']/u['n2'] for u in U]
    adjrd=[u['yd'] for u in U]
    print('raw RD range',100*min(rawrd),100*max(rawrd),'adj RD range',100*min(adjrd),100*max(adjrd))
    Rr=pool(rawrd,[u['vd'] for u in U])
    print(f"raw RD pooled w/ adj var {100*Rr['mu']:.3f} HK[{100*Rr['hk'][0]:.3f},{100*Rr['hk'][1]:.3f}] I2={Rr['I2']:.2f}")
    zv=[u['v'] for u in U if u['c']==0]
    print('c==0 exps',len(zv),'var range',min(zv),max(zv))
    zc=[u['v'] for u in U if min(u['a'],u['n1']-u['a'],u['c'],u['n2']-u['c'])==0]
    print('zero-cell exps',len(zc))
    print('MH corr',mh(U),'uncorr',mh(U,False))
    print('Egger',egger(U))
    print('LOO'); L=loo(U)
    for x in sorted(L,key=lambda x:x[1]): print('  %-18s RR %.3f DL[%.3f,%.3f] HK[%.3f,%.3f]'%x)
    for name,f in (('omit inferred',lambda u:u['exp'] not in('Rasooli','Abdollahi')),('IP',lambda u:u['route']=='IP'),('omit Garg',lambda u:u['exp']!='Garg'),('ec>0',lambda u:u['c']>0),('fu>=7',lambda u:u['exp'] not in('Rasooli','Mansouri','Abdollahi')),('first14',lambda u:u['exp'] in ('Badmasti','Singh','Rasooli','Araujo','Mansouri','Huang15','Abdollahi','Huang16','Akbari','Chaud','Qamsari','Ren','Hagag','Prather1','Prather2'))):
        us=[u for u in U if f(u)]; q=pooled(us); r=pooled(us,True)
        print(f"{name:14s} k={len(us)} N={sum(u['n1']+u['n2'] for u in us)} RR {np.exp(q['mu']):.3f} DL[{np.exp(q['dl'][0]):.3f},{np.exp(q['dl'][1]):.3f}] HK[{np.exp(q['hk'][0]):.3f},{np.exp(q['hk'][1]):.3f}] RD {100*r['mu']:.2f} HKRD[{100*r['hk'][0]:.2f},{100*r['hk'][1]:.2f}]")
    print('routes')
    gs=[]
    for r in ('IP','IN','IT'):
        us=[u for u in U if u['route']==r]; q=pooled(us); gs.append(q)
        aa=sum(u['a'] for u in us); nn=sum(u['n1'] for u in us); cc=sum(u['c'] for u in us); n2=sum(u['n2'] for u in us)
        print(r,len(us),len({u['pub'] for u in us}),f"{aa}/{nn} ({100*aa/nn:.1f}%) vs {cc}/{n2} ({100*cc/n2:.1f}%) RR {np.exp(q['mu']):.2f} [{np.exp(q['dl'][0]):.2f},{np.exp(q['dl'][1]):.2f}]", ('HK [%.2f,%.2f]'%(np.exp(q['hk'][0]),np.exp(q['hk'][1])) if 'hk' in q else ''))
    print('Qb route %.3f df %d p %.4f'%qbetween(gs))
    gs=[]
    for lab,f in (('Alum',lambda u:u['adj']=='Alum'),('Freund',lambda u:u['adj']=='Freund'),('Other/None',lambda u:u['adj'] in('Other','None'))):
        us=[u for u in U if f(u)]; q=pooled(us); gs.append(q)
        aa=sum(u['a'] for u in us); nn=sum(u['n1'] for u in us)
        print(lab,len(us),f"{aa}/{nn} RR {np.exp(q['mu']):.2f} [{np.exp(q['dl'][0]):.2f},{np.exp(q['dl'][1]):.2f}]")
    print('Qb adj %.3f df %d p %.4f'%qbetween(gs))
    print('platform')
    V=platform_units(U); print('units',len(V),'arms',sum(v['arms'] for v in V))
    g=collections.OrderedDict()
    for x in V: g.setdefault(x['sub'],[]).append(x)
    gs=[]
    for s,xs in g.items():
        aa=sum(x['a'] for x in xs); nn=sum(x['n1'] for x in xs)
        if len(xs)>1:
            q=pool([x['y'] for x in xs],[x['v'] for x in xs]); gs.append(q)
            print(f"{s}: units {len(xs)} arms {sum(x['arms'] for x in xs)} pubs {len({x['pub'] for x in xs})} {aa}/{nn} ({100*aa/nn:.1f}%) RR {np.exp(q['mu']):.2f} DL[{np.exp(q['dl'][0]):.2f},{np.exp(q['dl'][1]):.2f}] HK[{np.exp(q['hk'][0]):.2f},{np.exp(q['hk'][1]):.2f}]")
        else:
            x=xs[0]; print(f"{s}: units 1 {aa}/{nn} RR {np.exp(x['y']):.2f} [{np.exp(x['y']-Z*x['v']**.5):.2f},{np.exp(x['y']+Z*x['v']**.5):.2f}]")
    print('Qb platform %.3f df %d p %.4f'%qbetween(gs))
    print('Table1 rows w/ weights')
    ws=P['w']; tot=ws.sum()
    for u,w in zip(U,ws):
        print(f"{u['exp']:12s} {u['a']}/{u['n1']} ({100*u['a']/u['n1']:.1f}%) {u['c']}/{u['n2']} ({100*u['c']/u['n2']:.1f}%) w={100*w/tot:.1f} RR {np.exp(u['y']):.2f} [{np.exp(u['y']-Z*u['v']**.5):.2f},{np.exp(u['y']+Z*u['v']**.5):.2f}]")
    wt=sum(100*w/tot for u,w in zip(U,ws) if u['c']>0); print('weight of ec>0',wt)
    return U
print('=== k=22'); run(False)
print('\n=== k=23'); run(True)
