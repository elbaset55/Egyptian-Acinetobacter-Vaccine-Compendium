"""Track 1 meta-analysis (v5.0.0): experiment-level pooling, k = 22 (previous version) and k = 23 (current, Zhu 2025 added).
Run: python3 compute_track1_v5.py   (needs numpy, scipy). Prints every Track 1 number quoted in the manuscript."""
import numpy as np, collections, itertools
from scipy import stats

Z = stats.norm.ppf(.975)

# exp, pub, route, adjuvant, [(arm, platform, vaccinated events, vaccinated n)], control events, control n
S1, S2, S3, S4, S5 = 'OmpA', 'BamA/Oma87', 'OmpW', 'Other', 'Multivalent'
RAW = [
 ('Badmasti', 'Badmasti 2015', 'IP', 'Alum', [('AbOmpA', S1, 5, 7), ('Bap', S4, 3, 7), ('AbOmpA+Bap', S5, 7, 7)], 0, 7),
 ('Singh', 'Singh 2017', 'IN', 'Alum', [('rBamA', S2, 8, 10)], 0, 10),
 ('Rasooli', 'Rasooli 2020', 'IP', 'Freund', [('rOma87', S2, 8, 8)], 0, 6),
 ('Araujo', 'Araujo 2021', 'IP', 'Alum', [('IB-rBamA', S2, 7, 10)], 3, 10),
 ('Mansouri', 'Mansouri 2023', 'IP', 'Freund', [('Oma87', S2, 14, 14), ('Bap', S4, 14, 14), ('Oma87+Bap', S5, 14, 14)], 7, 14),
 ('Huang15', 'Huang 2015', 'IP', 'Alum', [('Trx-OmpW', S3, 6, 6)], 1, 6),
 ('Abdollahi', 'Abdollahi 2023', 'IN', 'Freund', [('OmpW2', S3, 8, 8), ('OmpW2 ep1+3', S3, 8, 8)], 0, 8),
 ('Huang16', 'Huang 2016', 'IP', 'Alum', [('Omp22 50', S4, 6, 6), ('Omp22 20', S4, 2, 6), ('Omp22 10', S4, 2, 6), ('Omp22 5', S4, 0, 6)], 0, 6),
 ('Akbari', 'Akbari 2022', 'IP', 'Freund', [('BauA l7', S4, 3, 7), ('Omp34 l3', S4, 3, 7), ('BauA+Omp34', S5, 5, 7)], 0, 7),
 ('Chaud', 'Chaudhuri 2022', 'IP', 'Freund', [('rBauA', S4, 6, 6), ('l5', S4, 4, 6), ('l7', S4, 6, 6), ('l8', S4, 3, 6), ('l7+5', S5, 5, 6), ('l8+5', S5, 4, 6), ('l8+7+5', S5, 5, 6)], 0, 6),
 ('Qamsari', 'Qamsari 2020', 'IP', 'Freund', [('rZnuD', S4, 5, 8), ('l2', S4, 3, 8), ('l5', S4, 2, 8), ('l7', S4, 4, 8), ('l11', S4, 2, 6), ('4-loop', S5, 8, 8)], 0, 8),
 ('Ren', 'Ren 2019', 'IP', 'Freund', [('rMEP', S5, 8, 9)], 0, 9),
 ('Hagag', 'Hagag 2022', 'IP', 'Alum', [('Wza', S4, 7, 10), ('YiaD', S4, 6, 10), ('Wza+YiaD', S5, 10, 10)], 2, 10),
 ('Prather1', 'Prather 2026', 'IP', 'Other', [('AMEV1', S5, 6, 10), ('AMEV2', S5, 8, 10)], 0, 10),
 ('Prather2', 'Prather 2026', 'IP', 'Other', [('AMEV2', S5, 7, 10), ('AMEV5', S5, 9, 10)], 0, 10),
 ('Singh16', 'Singh 2016', 'IT', 'Freund', [('FilF', S4, 5, 10)], 0, 10),
 ('Garg', 'Garg 2016', 'IT', 'Freund', [('NucAb', S4, 2, 10)], 0, 10),
 ('Skern', 'Skerniskyte 2019', 'IP', 'Freund', [('Blp1', S4, 3, 5)], 0, 5),
 ('Behrouz', 'Behrouz 2024', 'IP', 'None', [('FliC-Omp22', S4, 6, 8), ('Omp22', S4, 3, 8)], 0, 8),
 ('FreitasAg', 'Freitas 2024', 'IP', 'Other', [('AgNP', S4, 7, 7)], 0, 7),
 ('FreitasAlum', 'Freitas 2024', 'IP', 'Alum', [('Alum', S4, 7, 7)], 0, 7),
 ('Jeffreys', 'Jeffreys 2024', 'IN', 'Other', [('AMEV2', S5, 6, 10)], 0, 10),
]
ZHU = ('Zhu', 'Zhu 2025', 'IT', 'Mixed', [('rOmpW+Freund', S3, 4, 6), ('DCpep-NM-PLGA-rOmpW', S3, 5, 6)], 0, 12)


def build(zhu):
    raw = RAW + ([ZHU] if zhu else [])
    U = []
    for e, pub, rt, adj, arms, c, n2 in raw:
        a = sum(x[2] for x in arms); n1 = sum(x[3] for x in arms)
        U.append(dict(exp=e, pub=pub, route=rt, adj=adj, arms=arms, a=a, n1=n1, c=c, n2=n2))
    for u in U:
        u['y'], u['v'] = eff(u['a'], u['n1'], u['c'], u['n2'])
        u['yd'], u['vd'] = effrd(u['a'], u['n1'], u['c'], u['n2'])
    return U


def eff(a, n1, c, n2):
    b = n1 - a; d = n2 - c
    if min(a, b, c, d) <= 1e-9:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    N1 = a + b; N2 = c + d
    return np.log((a / N1) / (c / N2)), 1 / a - 1 / N1 + 1 / c - 1 / N2


def effrd(a, n1, c, n2):
    if min(a, n1 - a, c, n2 - c) <= 1e-9:
        a, c, n1, n2 = a + .5, c + .5, n1 + 1, n2 + 1
    p1, p2 = a / n1, c / n2
    return p1 - p2, p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2


def pool(y, v):
    y = np.array(y); v = np.array(v); k = len(y)
    w = 1 / v; yb = (w * y).sum() / w.sum(); Q = (w * (y - yb) ** 2).sum(); df = k - 1
    C = w.sum() - (w ** 2).sum() / w.sum(); tau2 = max(0, (Q - df) / C) if df > 0 else 0
    ws = 1 / (v + tau2); mu = (ws * y).sum() / ws.sum(); se = (1 / ws.sum()) ** .5
    I2 = max(0, (Q - df) / Q) * 100 if Q > 0 and df > 0 else 0
    o = dict(k=k, mu=mu, se=se, tau2=tau2, Q=Q, df=df, I2=I2, w=ws)
    o['dl'] = (mu - Z * se, mu + Z * se)
    if df > 0:
        qh = (ws * (y - mu) ** 2).sum() / df; seh = (max(1, qh) / ws.sum()) ** .5
        t = stats.t.ppf(.975, df); o['qh'] = qh; o['hk'] = (mu - t * seh, mu + t * seh); o['t'] = mu / seh
        o['pQ'] = 1 - stats.chi2.cdf(Q, df)
        o['p_hk'] = 2 * (1 - stats.t.cdf(abs(mu / seh), df))
    if k > 2:
        tp = stats.t.ppf(.975, k - 2); pi = (se ** 2 + tau2) ** .5; o['pi'] = (mu - tp * pi, mu + tp * pi)
    o['p_z'] = 2 * (1 - stats.norm.cdf(abs(mu / se)))
    return o


def pooled(U, rd=False):
    return pool([u['yd' if rd else 'y'] for u in U], [u['vd' if rd else 'v'] for u in U])


def mh(U, corr=True):
    """Mantel-Haenszel RR with +0.5 on every table that has a zero cell; Greenland-Robins variance."""
    num = den = 0; P = R = S = 0
    for u in U:
        a, n1, c, n2 = u['a'], u['n1'], u['c'], u['n2']
        if corr and min(a, n1 - a, c, n2 - c) == 0:
            a, c, n1, n2 = a + .5, c + .5, n1 + 1, n2 + 1
        N = n1 + n2
        num += a * n2 / N; den += c * n1 / N
        Pi = (n1 * n2 * (a + c) - a * c * N) / N ** 2
        P += Pi; R += a * n2 / N; S += c * n1 / N
    rr = num / den
    var = P / (R * S)
    se = var ** .5
    return rr, (np.exp(np.log(rr) - Z * se), np.exp(np.log(rr) + Z * se))


def egger(U):
    y = np.array([u['y'] for u in U]); v = np.array([u['v'] for u in U]); se = v ** .5; prec = 1 / se; snd = y / se; n = len(y)
    sl = stats.linregress(prec, snd); res = snd - (sl.intercept + sl.slope * prec); s2 = (res ** 2).sum() / (n - 2)
    se_i = np.sqrt(s2 * (1 / n + prec.mean() ** 2 / ((prec - prec.mean()) ** 2).sum()))
    p = 2 * (1 - stats.t.cdf(abs(sl.intercept / se_i), n - 2))
    return sl.intercept, se_i, p


def loo(U):
    out = []
    for p in dict.fromkeys(u['pub'] for u in U):
        q = pooled([u for u in U if u['pub'] != p])
        out.append((p, np.exp(q['mu']), np.exp(q['dl'][0]), np.exp(q['dl'][1]), np.exp(q['hk'][0]), np.exp(q['hk'][1])))
    return out


def platform_units(U):
    V = []
    for u in U:
        g = collections.OrderedDict()
        for arm in u['arms']:
            g.setdefault(arm[1], []).append(arm)
        m = len(g)
        for s, xs in g.items():
            a = sum(x[2] for x in xs); n1 = sum(x[3] for x in xs); c = u['c'] / m; n2 = u['n2'] / m
            y, v = eff(a, n1, c, n2)
            V.append(dict(exp=u['exp'], pub=u['pub'], sub=s, a=a, n1=n1, c=c, n2=n2, y=y, v=v, arms=len(xs)))
    return V


def qbetween(groups):
    mus = np.array([g['mu'] for g in groups]); ses = np.array([g['se'] for g in groups])
    w = 1 / ses ** 2; m = (w * mus).sum() / w.sum(); Q = (w * (mus - m) ** 2).sum(); df = len(mus) - 1
    return Q, df, 1 - stats.chi2.cdf(Q, df)


def fmt(x, nd=2):
    return f'{x:.{nd}f}'


# ---------------- report ----------------
import sys, numpy as np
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
    for name,f in (('omit inferred',lambda u:u['exp'] not in('Rasooli','Abdollahi')),('IP',lambda u:u['route']=='IP'),('omit Garg',lambda u:u['exp']!='Garg'),('ec>0',lambda u:u['c']>0),('fu>=7',lambda u:u['exp'] not in('Rasooli','Mansouri','Abdollahi')),('primary-search set',lambda u:u['exp'] in ('Badmasti','Singh','Rasooli','Araujo','Mansouri','Huang15','Abdollahi','Huang16','Akbari','Chaud','Qamsari','Ren','Hagag','Prather1','Prather2','Zhu'))):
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
