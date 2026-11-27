"""Track 1 analysis module (experiment-level), k = 22 (ZHU=False) or k = 23 (ZHU=True).
Reproduces the numbers in the delivered manuscript at k = 22 before Zhu 2025 is added."""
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
