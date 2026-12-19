"""Track 1 meta-analysis & extended estimator/sensitivity suite (JTM revised v5.0.4, 2026-12-19).
Zenodo v5.0.4 DOI: 10.5281/zenodo.25405372 | Concept DOI: 10.5281/zenodo.24214866
Run: python compute_track1_v5.py (needs numpy, scipy).
Computes DL, HKSJ, 95% PI, Fixed-effect IV, Mantel-Haenszel, global REML, Sidik-Jonkman (SJ),
Egger, Peters, Harbord, and sensitivity scenarios (Zhu saline-only control, Hagag summed controls N=618,
Mansouri LOO & reduced-denominator, OmpW peptide vs full-length, Behrouz reclassification, OmpA split-control).
"""
import collections
import csv
import json
import math
import os
import numpy as np
from scipy import optimize, stats

Z = stats.norm.ppf(0.975)

# exp, pub, route, adjuvant, [(arm, platform, vaccinated events, vaccinated n)], control events, control n
S1, S2, S3, S4, S5 = "OmpA", "BamA/Oma87", "OmpW", "Other", "Multivalent"
RAW = [
    ("Badmasti", "Badmasti 2015", "IP", "Alum", [("AbOmpA", S1, 5, 7), ("Bap", S4, 3, 7), ("AbOmpA+Bap", S5, 7, 7)], 0, 7),
    ("Singh", "Singh 2017", "IN", "Alum", [("rBamA", S2, 8, 10)], 0, 10),
    ("Rasooli", "Rasooli 2020", "IP", "Freund", [("rOma87", S2, 8, 8)], 0, 6),
    ("Araujo", "Araujo 2021", "IP", "Alum", [("IB-rBamA", S2, 7, 10)], 3, 10),
    ("Mansouri", "Mansouri 2023", "IP", "Freund", [("Oma87", S2, 14, 14), ("Bap", S4, 14, 14), ("Oma87+Bap", S5, 14, 14)], 7, 14),
    ("Huang15", "Huang 2015", "IP", "Alum", [("Trx-OmpW", S3, 6, 6)], 1, 6),
    ("Abdollahi", "Abdollahi 2023", "IN", "Freund", [("OmpW2", S3, 8, 8), ("OmpW2 ep1+3", S3, 8, 8)], 0, 8),
    ("Huang16", "Huang 2016", "IP", "Alum", [("Omp22 50", S4, 6, 6), ("Omp22 20", S4, 2, 6), ("Omp22 10", S4, 2, 6), ("Omp22 5", S4, 0, 6)], 0, 6),
    ("Akbari", "Akbari 2022", "IP", "Freund", [("BauA l7", S4, 3, 7), ("Omp34 l3", S4, 3, 7), ("BauA+Omp34", S5, 5, 7)], 0, 7),
    ("Chaud", "Chaudhuri 2022", "IP", "Freund", [("rBauA", S4, 6, 6), ("l5", S4, 4, 6), ("l7", S4, 6, 6), ("l8", S4, 3, 6), ("l7+5", S5, 5, 6), ("l8+5", S5, 4, 6), ("l8+7+5", S5, 5, 6)], 0, 6),
    ("Qamsari", "Qamsari 2020", "IP", "Freund", [("rZnuD", S4, 5, 8), ("l2", S4, 3, 8), ("l5", S4, 2, 8), ("l7", S4, 4, 8), ("l11", S4, 2, 6), ("4-loop", S5, 8, 8)], 0, 8),
    ("Ren", "Ren 2019", "IP", "Freund", [("rMEP", S5, 8, 9)], 0, 9),
    ("Hagag", "Hagag 2022", "IP", "Alum", [("Wza", S4, 7, 10), ("YiaD", S4, 6, 10), ("Wza+YiaD", S5, 10, 10)], 2, 10),
    ("Prather1", "Prather 2026", "IP", "Other", [("AMEV1", S5, 6, 10), ("AMEV2", S5, 8, 10)], 0, 10),
    ("Prather2", "Prather 2026", "IP", "Other", [("AMEV2", S5, 7, 10), ("AMEV5", S5, 9, 10)], 0, 10),
    ("Singh16", "Singh 2016", "IT", "Freund", [("FilF", S4, 5, 10)], 0, 10),
    ("Garg", "Garg 2016", "IT", "Freund", [("NucAb", S4, 2, 10)], 0, 10),
    ("Skern", "Skerniskyte 2019", "IP", "Freund", [("Blp1", S4, 3, 5)], 0, 5),
    ("Behrouz", "Behrouz 2024", "IP", "None", [("FliC-Omp22", S4, 6, 8), ("Omp22", S4, 3, 8)], 0, 8),
    ("FreitasAg", "Freitas 2024", "IP", "Other", [("AgNP", S4, 7, 7)], 0, 7),
    ("FreitasAlum", "Freitas 2024", "IP", "Alum", [("Alum", S4, 7, 7)], 0, 7),
    ("Jeffreys", "Jeffreys 2024", "IN", "Other", [("AMEV2", S5, 6, 10)], 0, 10),
]
ZHU = ("Zhu", "Zhu 2025", "IT", "Mixed", [("rOmpW+Freund", S3, 4, 6), ("DCpep-NM-PLGA-rOmpW", S3, 5, 6)], 0, 12)


def eff(a, n1, c, n2):
    b = n1 - a; d = n2 - c
    if min(a, b, c, d) <= 1e-9:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    N1 = a + b; N2 = c + d
    return np.log((a / N1) / (c / N2)), 1.0 / a - 1.0 / N1 + 1.0 / c - 1.0 / N2


def effrd(a, n1, c, n2):
    if min(a, n1 - a, c, n2 - c) <= 1e-9:
        a, c, n1, n2 = a + 0.5, c + 0.5, n1 + 1.0, n2 + 1.0
    p1, p2 = a / n1, c / n2
    return p1 - p2, p1 * (1.0 - p1) / n1 + p2 * (1.0 - p2) / n2


def build(zhu=True, overrides=None):
    raw = list(RAW) + ([ZHU] if zhu else [])
    if overrides:
        new_raw = []
        for row in raw:
            e = row[0]
            if e in overrides:
                new_raw.append(overrides[e](row))
            else:
                new_raw.append(row)
        raw = new_raw
    U = []
    for e, pub, rt, adj, arms, c, n2 in raw:
        a = sum(x[2] for x in arms); n1 = sum(x[3] for x in arms)
        y, v = eff(a, n1, c, n2)
        yd, vd = effrd(a, n1, c, n2)
        U.append(dict(exp=e, pub=pub, route=rt, adj=adj, arms=arms, a=a, n1=n1, c=c, n2=n2, y=y, v=v, yd=yd, vd=vd))
    return U


def pool(y, v):
    y = np.asarray(y, dtype=float); v = np.asarray(v, dtype=float); k = len(y)
    w = 1.0 / v; yb = (w * y).sum() / w.sum(); Q = (w * (y - yb) ** 2).sum(); df = k - 1
    C = w.sum() - (w ** 2).sum() / w.sum(); tau2 = max(0.0, (Q - df) / C) if df > 0 else 0.0
    ws = 1.0 / (v + tau2); mu = (ws * y).sum() / ws.sum(); se = math.sqrt(1.0 / ws.sum())
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 and df > 0 else 0.0
    o = dict(k=k, mu=float(mu), se=float(se), tau2=float(tau2), Q=float(Q), df=df, I2=float(I2), w=ws, fe_mu=float(yb), fe_se=float(math.sqrt(1.0 / w.sum())))
    o["dl"] = (float(mu - Z * se), float(mu + Z * se))
    o["fe"] = (float(yb - Z * o["fe_se"]), float(yb + Z * o["fe_se"]))
    if df > 0:
        qh = float((ws * (y - mu) ** 2).sum() / df)
        seh = math.sqrt(max(1.0, qh) / ws.sum())
        t = float(stats.t.ppf(0.975, df))
        o["qh"] = qh; o["hk"] = (float(mu - t * seh), float(mu + t * seh)); o["t"] = float(mu / seh)
        o["pQ"] = float(1.0 - stats.chi2.cdf(Q, df))
        o["p_hk"] = float(2.0 * (1.0 - stats.t.cdf(abs(mu / seh), df)))
    if k > 2:
        tp = float(stats.t.ppf(0.975, k - 2)); pi = math.sqrt(se ** 2 + tau2)
        o["pi"] = (float(mu - tp * pi), float(mu + tp * pi))
    o["p_z"] = float(2.0 * (1.0 - stats.norm.cdf(abs(mu / se))))
    return o


def pool_reml(y, v):
    """Exact REML maximization over tau2 >= 0 using fine grid + bounded Brent refinement."""
    y = np.asarray(y, dtype=float); v = np.asarray(v, dtype=float); k = len(y); df = k - 1
    def nll(tau2):
        tau2 = max(0.0, float(tau2))
        w = 1.0 / (v + tau2)
        sw = w.sum()
        mu = (w * y).sum() / sw
        return 0.5 * (np.log(v + tau2).sum() + math.log(sw) + ((w * (y - mu) ** 2).sum()))
    grid = np.linspace(0.0, 5.0, 501)
    best_t = float(grid[int(np.argmin([nll(t) for t in grid]))])
    lo_b = max(0.0, best_t - 0.1)
    hi_b = best_t + 0.1
    opt = optimize.minimize_scalar(nll, bounds=(lo_b, hi_b), method="bounded")
    tau2 = float(opt.x)
    if nll(0.0) <= nll(tau2):
        tau2 = 0.0
    w = 1.0 / (v + tau2)
    mu = float((w * y).sum() / w.sum())
    se = math.sqrt(1.0 / w.sum())
    qh = float((w * (y - mu) ** 2).sum() / df)
    seh = math.sqrt(max(1.0, qh) / w.sum())
    tcrit = float(stats.t.ppf(0.975, df))
    return dict(
        tau2=tau2, RR=math.exp(mu),
        wald=(math.exp(mu - Z * se), math.exp(mu + Z * se)),
        hksj=(math.exp(mu - tcrit * seh), math.exp(mu + tcrit * seh)),
    )


def pool_sj(y, v):
    """Two-step Sidik-Jonkman (2005/2007) heterogeneity estimator."""
    y = np.asarray(y, dtype=float); v = np.asarray(v, dtype=float); k = len(y); df = k - 1
    mu0 = y.mean()
    tau2_0 = max(1e-8, float(((y - mu0) ** 2).sum() / k))
    w_star = 1.0 / (v / tau2_0 + 1.0)
    mu_star = (w_star * y).sum() / w_star.sum()
    tau2 = max(0.0, float((w_star * (y - mu_star) ** 2).sum() / df))
    w = 1.0 / (v + tau2)
    mu = float((w * y).sum() / w.sum())
    se = math.sqrt(1.0 / w.sum())
    qh = float((w * (y - mu) ** 2).sum() / df)
    seh = math.sqrt(max(1.0, qh) / w.sum())
    tcrit = float(stats.t.ppf(0.975, df))
    return dict(
        tau2=tau2, RR=math.exp(mu),
        wald=(math.exp(mu - Z * se), math.exp(mu + Z * se)),
        hksj=(math.exp(mu - tcrit * seh), math.exp(mu + tcrit * seh)),
    )


def pooled(U, rd=False):
    return pool([u["yd" if rd else "y"] for u in U], [u["vd" if rd else "v"] for u in U])


def mh(U, corr=True):
    num = den = 0.0; P = R = S = 0.0
    for u in U:
        a, n1, c, n2 = u["a"], u["n1"], u["c"], u["n2"]
        if corr and min(a, n1 - a, c, n2 - c) == 0:
            a, c, n1, n2 = a + 0.5, c + 0.5, n1 + 1.0, n2 + 1.0
        N = n1 + n2
        num += a * n2 / N; den += c * n1 / N
        Pi = (n1 * n2 * (a + c) - a * c * N) / (N ** 2)
        P += Pi; R += a * n2 / N; S += c * n1 / N
    rr = num / den
    se = math.sqrt(P / (R * S))
    return float(rr), (float(math.exp(math.log(rr) - Z * se)), float(math.exp(math.log(rr) + Z * se)))


def egger(U):
    y = np.array([u["y"] for u in U]); v = np.array([u["v"] for u in U]); se = np.sqrt(v); prec = 1.0 / se; snd = y / se; n = len(y)
    sl = stats.linregress(prec, snd); res = snd - (sl.intercept + sl.slope * prec); s2 = (res ** 2).sum() / (n - 2)
    se_i = math.sqrt(s2 * (1.0 / n + prec.mean() ** 2 / ((prec - prec.mean()) ** 2).sum()))
    t_val = sl.intercept / se_i
    p = float(2.0 * (1.0 - stats.t.cdf(abs(t_val), n - 2)))
    return float(sl.intercept), float(se_i), float(t_val), p


def peters_and_harbord(U):
    ev = np.array([u["a"] for u in U], dtype=float)
    nv = np.array([u["n1"] for u in U], dtype=float)
    ec = np.array([u["c"] for u in U], dtype=float)
    nc = np.array([u["n2"] for u in U], dtype=float)
    n = nv + nc; m1 = ev + ec; m0 = n - m1
    zm = (ev == 0) | (nv - ev == 0) | (ec == 0) | (nc - ec == 0)
    a, b, c, d = ev + 0.5 * zm, (nv - ev) + 0.5 * zm, ec + 0.5 * zm, (nc - ec) + 0.5 * zm
    lor = np.log((a * d) / (b * c))
    w_p = m1 * m0 / n
    X = np.column_stack([np.ones_like(n), 1.0 / n])
    W = np.diag(w_p)
    beta = np.linalg.inv(X.T @ W @ X) @ (X.T @ W @ lor)
    resid = lor - X @ beta
    s2 = float((w_p * resid ** 2).sum() / (len(n) - 2))
    cov = s2 * np.linalg.inv(X.T @ W @ X)
    t_pet = float(beta[1] / math.sqrt(cov[1, 1]))
    p_pet = float(2.0 * (1.0 - stats.t.cdf(abs(t_pet), len(n) - 2)))

    Z_h = ev - m1 * nv / n
    V_h = m1 * m0 * nv * nc / ((n ** 2) * (n - 1.0))
    y_h = Z_h / np.sqrt(V_h)
    Xh = np.column_stack([np.ones_like(V_h), np.sqrt(V_h)])
    bh, _, _, _ = np.linalg.lstsq(Xh, y_h, rcond=None)
    s2h = float(((y_h - Xh @ bh) ** 2).sum() / (len(n) - 2))
    covh = s2h * np.linalg.inv(Xh.T @ Xh)
    t_harb = float(bh[0] / math.sqrt(covh[0, 0]))
    p_harb = float(2.0 * (1.0 - stats.t.cdf(abs(t_harb), len(n) - 2)))
    return dict(peters_slope=float(beta[1]), peters_t=t_pet, peters_p=p_pet, harbord_intercept=float(bh[0]), harbord_t=t_harb, harbord_p=p_harb)


def platform_units(U):
    V = []
    for u in U:
        g = collections.OrderedDict()
        for arm in u["arms"]:
            g.setdefault(arm[1], []).append(arm)
        m = len(g)
        for s, xs in g.items():
            a = sum(x[2] for x in xs); n1 = sum(x[3] for x in xs); c = u["c"] / m; n2 = u["n2"] / m
            y, v = eff(a, n1, c, n2)
            V.append(dict(exp=u["exp"], pub=u["pub"], sub=s, a=a, n1=n1, c=c, n2=n2, y=y, v=v, arms=len(xs)))
    return V


def run_all():
    U23 = build(True)
    U22 = build(False)
    P23 = pooled(U23)
    R23 = pooled(U23, True)
    y23 = [u["y"] for u in U23]; v23 = [u["v"] for u in U23]
    reml23 = pool_reml(y23, v23)
    sj23 = pool_sj(y23, v23)
    mhc = mh(U23, True); mhu = mh(U23, False)
    eg23 = egger(U23)
    ph23 = peters_and_harbord(U23)

    # Key sensitivities
    U_zhu_ns = build(True, {"Zhu": lambda r: (r[0], r[1], r[2], r[3], r[4], 0, 6)})
    P_zhu_ns = pooled(U_zhu_ns)

    U_hagag_sum = build(True, {"Hagag": lambda r: (r[0], r[1], r[2], r[3], r[4], 6, 30)})
    P_hagag_sum = pooled(U_hagag_sum)

    U_no_mans = [u for u in U23 if u["exp"] != "Mansouri"]
    P_no_mans = pooled(U_no_mans)

    # Mansouri reduced-denominator check (if 6 mice/group removed for 24h CFU + 48h histology -> n=8/group -> 24/24 vs 4/8)
    U_mans_n8 = build(True, {"Mansouri": lambda r: (r[0], r[1], r[2], r[3], [(a[0], a[1], 8, 8) for a in r[4]], 4, 8)})
    P_mans_n8 = pooled(U_mans_n8)

    # OmpW full-length only (exclude Zhu synthetic peptide from OmpW subgroup)
    V23 = platform_units(U23)
    ompw_all = [x for x in V23 if x["sub"] == S3]
    ompw_fl = [x for x in ompw_all if x["exp"] != "Zhu"]
    p_ompw_all = pool([x["y"] for x in ompw_all], [x["v"] for x in ompw_all])
    p_ompw_fl = pool([x["y"] for x in ompw_fl], [x["v"] for x in ompw_fl])

    # Behrouz FliC-Omp22 reclassified as Multivalent/chimeric
    U_beh = build(True, {"Behrouz": lambda r: (r[0], r[1], r[2], r[3], [("FliC-Omp22", S5, 6, 8), ("Omp22", S4, 3, 8)], 0, 8)})
    V_beh = platform_units(U_beh)
    p_beh_multi = pool([x["y"] for x in V_beh if x["sub"] == S5], [x["v"] for x in V_beh if x["sub"] == S5])
    p_beh_other = pool([x["y"] for x in V_beh if x["sub"] == S4], [x["v"] for x in V_beh if x["sub"] == S4])

    # OmpA split-control check (0/2.3333)
    ompa_unit = [x for x in V23 if x["sub"] == S1][0]

    a_tot = sum(u["a"] for u in U23); n1_tot = sum(u["n1"] for u in U23)
    c_tot = sum(u["c"] for u in U23); n2_tot = sum(u["n2"] for u in U23)
    mans_wt = float((P23["w"] / P23["w"].sum() * 100.0)[4])
    crude_rr = (a_tot / n1_tot) / (c_tot / n2_tot)

    summary = {
        "primary_k23": {
            "k": 23, "N": int(n1_tot + n2_tot), "vacc": f"{a_tot}/{n1_tot} ({100*a_tot/n1_tot:.1f}%)", "ctrl": f"{c_tot}/{n2_tot} ({100*c_tot/n2_tot:.1f}%)",
            "crude_survival_ratio": round(crude_rr, 2),
            "DL_RR": round(math.exp(P23["mu"]), 4), "DL_Wald_CI": [round(math.exp(x), 4) for x in P23["dl"]],
            "HKSJ_CI": [round(math.exp(x), 4) for x in P23["hk"]], "PI_95": [round(math.exp(x), 4) for x in P23["pi"]],
            "Q": round(P23["Q"], 4), "p_Q": round(P23["pQ"], 4), "I2_pct": round(P23["I2"], 2), "tau2": round(P23["tau2"], 4),
            "RD_pp": round(100 * R23["mu"], 2), "RD_HKSJ_CI_pp": [round(100 * x, 2) for x in R23["hk"]], "RD_I2_pct": round(R23["I2"], 2),
            "Mansouri_weight_pct": round(mans_wt, 2),
        },
        "alternative_estimators_k23": {
            "REML": {"tau2": round(reml23["tau2"], 4), "RR": round(reml23["RR"], 4), "Wald_CI": [round(x, 4) for x in reml23["wald"]], "HKSJ_CI": [round(x, 4) for x in reml23["hksj"]]},
            "Sidik_Jonkman": {"tau2": round(sj23["tau2"], 4), "RR": round(sj23["RR"], 4), "Wald_CI": [round(x, 4) for x in sj23["wald"]], "HKSJ_CI": [round(x, 4) for x in sj23["hksj"]]},
            "Fixed_effect_IV": {"RR": round(math.exp(P23["fe_mu"]), 4), "CI": [round(math.exp(x), 4) for x in P23["fe"]]},
            "Mantel_Haenszel_corr": {"RR": round(mhc[0], 4), "CI": [round(x, 4) for x in mhc[1]]},
            "Mantel_Haenszel_uncorr": {"RR": round(mhu[0], 4), "CI": [round(x, 4) for x in mhu[1]]},
        },
        "small_study_tests": {
            "Egger": {"intercept": round(eg23[0], 4), "se": round(eg23[1], 4), "t": round(eg23[2], 3), "p": eg23[3]},
            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in ph23.items()},
        },
        "sensitivities": {
            "Zhu_excluded_k22": {"k": 22, "N": 574, "RR_DL": round(math.exp(pooled(U22)["mu"]), 4), "HKSJ_CI": [round(math.exp(x), 4) for x in pooled(U22)["hk"]]},
            "Zhu_NS_only_ctrl_0_of_6": {"k": 23, "N": 592, "RR_DL": round(math.exp(P_zhu_ns["mu"]), 4), "Wald_CI": [round(math.exp(x), 4) for x in P_zhu_ns["dl"]], "HKSJ_CI": [round(math.exp(x), 4) for x in P_zhu_ns["hk"]]},
            "Hagag_summed_controls_6_of_30": {"k": 23, "N": 618, "RR_DL": round(math.exp(P_hagag_sum["mu"]), 4), "Wald_CI": [round(math.exp(x), 4) for x in P_hagag_sum["dl"]], "HKSJ_CI": [round(math.exp(x), 4) for x in P_hagag_sum["hk"]]},
            "Mansouri_excluded_k22": {"k": 22, "N": 542, "RR_DL": round(math.exp(P_no_mans["mu"]), 4), "HKSJ_CI": [round(math.exp(x), 4) for x in P_no_mans["hk"]]},
            "Mansouri_n8_per_group_sensitivity": {"k": 23, "N": 574, "RR_DL": round(math.exp(P_mans_n8["mu"]), 4), "Wald_CI": [round(math.exp(x), 4) for x in P_mans_n8["dl"]], "HKSJ_CI": [round(math.exp(x), 4) for x in P_mans_n8["hk"]]},
            "OmpW_all_3_units_incl_Zhu_peptide": {"k": 3, "surv": "31/34 (91.2%)", "RR_DL": round(math.exp(p_ompw_all["mu"]), 4), "Wald_CI": [round(math.exp(x), 4) for x in p_ompw_all["dl"]]},
            "OmpW_full_length_only_excl_Zhu_peptide": {"k": 2, "surv": "22/22 (100.0%)", "RR_DL": round(math.exp(p_ompw_fl["mu"]), 4), "Wald_CI": [round(math.exp(x), 4) for x in p_ompw_fl["dl"]]},
            "Behrouz_FliC_Omp22_as_Multivalent": {
                "Multivalent_RR_DL": round(math.exp(p_beh_multi["mu"]), 4), "Multivalent_CI": [round(math.exp(x), 4) for x in p_beh_multi["dl"]],
                "Other_single_RR_DL": round(math.exp(p_beh_other["mu"]), 4), "Other_single_CI": [round(math.exp(x), 4) for x in p_beh_other["dl"]],
            },
            "OmpA_Badmasti_split_control": {"vacc": "5/7", "ctrl_split": "0/2.3333 (1/3 of shared 0/7)", "RR": round(math.exp(ompa_unit["y"]), 4)},
        },
    }
    print(json.dumps(summary, indent=2))
    base_dir = os.path.dirname(os.path.abspath(__file__))
    for dname in ("Data", "data"):
        cand = os.path.normpath(os.path.join(base_dir, "..", dname))
        if os.path.isdir(cand):
            with open(os.path.join(cand, "meta_analysis_results_extended.json"), "w", encoding="utf-8") as f:
                json.dump(summary, f, indent=2)
            break


if __name__ == "__main__":
    run_all()
