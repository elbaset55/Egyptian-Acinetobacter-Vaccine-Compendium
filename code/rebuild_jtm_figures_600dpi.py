import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mt
from matplotlib.patches import FancyBboxPatch, Polygon, Patch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from matplotlib.colors import ListedColormap
import numpy as np
from scipy import stats as st
from decimal import Decimal, ROUND_HALF_UP
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.normpath(os.path.join(CODE_DIR, ".."))
AF1_DIR = r"c:\Users\Dr\Desktop\دؤافت\JTM_Additional_File_1_Data_and_Figures\additional_file_1"
SCRIPTS_DIR = CODE_DIR if os.path.isfile(os.path.join(CODE_DIR, "compute_track1_v5.py")) else os.path.join(AF1_DIR, "Scripts")
REPO_FIG_DIR = os.path.join(REPO_ROOT, "figures") if os.path.isdir(os.path.join(REPO_ROOT, "figures")) else None
AF1_FIG_DIR = os.path.join(AF1_DIR, "Figures") if os.path.isdir(os.path.join(AF1_DIR, "Figures")) else None
FIG_DIR = REPO_FIG_DIR or AF1_FIG_DIR or CODE_DIR
sys.path.insert(0, SCRIPTS_DIR)
import compute_track1_v5 as an

plt.rcParams.update({
    "font.family": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.titlesize": 8.5,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#2c3c56",
})

W = 7.087
INK = "#0f294a"
BLUE = "#1d4ed8"
TEAL = "#0d9488"
NAVY = "#1e3a8a"
SLATE = "#64748b"
ORANGE = "#d97706"
PURPLE = "#6d28d9"
AMBER = "#fbbf24"
SKY = "#e7f1fe"
Z = an.Z


def pct1(a, n):
    v = (Decimal(a) * Decimal(100) / Decimal(n)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    return f"{v}%"


def save_600(fig, name):
    out_png = os.path.join(FIG_DIR, f"{name}.png")
    fig.savefig(out_png, dpi=600)
    plt.close(fig)
    im = Image.open(out_png).convert("RGB")
    im.save(out_png, dpi=(600, 600))
    if REPO_FIG_DIR:
        out_tif = os.path.join(REPO_FIG_DIR, f"{name}.tif")
        im.save(out_tif, compression="tiff_lzw", dpi=(600, 600))
    if AF1_FIG_DIR and os.path.normpath(AF1_FIG_DIR) != os.path.normpath(FIG_DIR):
        im.save(os.path.join(AF1_FIG_DIR, f"{name}.png"), dpi=(600, 600))
    return im.size, im.info.get("dpi")


# ---------------- FIGURE 1: Search Archive Reconstruction (Honest Option A) ----------------
def build_fig1():
    H = 5.95
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

    ax.text(50, 96.6, "Search archive reconstruction and included evidence sets", ha="center", va="center", fontsize=10.5, fontweight="bold", color=INK)
    ax.text(50, 93.3, "Consolidated inventory of preserved files; complete historical screening logs unavailable", ha="center", va="center", fontsize=8.0, color="#475569")

    def draw_panel(x, y, w, h, title, body_lines, fc="#f8fafc", ec="#1d4ed8", title_col=INK, dy=3.45, fs=7.5):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec=ec, lw=1.0)
        ax.add_patch(p)
        ax.text(x + 1.5, y + h - 2.0, title, ha="left", va="top", fontsize=8.3, fontweight="bold", color=title_col)
        yy = y + h - 5.4
        for line in body_lines:
            ax.text(x + 1.5, yy, line, ha="left", va="top", fontsize=fs, color="#1e293b")
            yy -= dy

    draw_panel(
        2.5, 53.5, 46.2, 36.2,
        "Preserved search & extraction archives",
        [
            "• PubMed Q1–Q4: 219 entries, 208 PMIDs (163 DOIs)",
            "  Q1=46, Q2=56, Q3=74; Q4=43/97 (54 overlap absent)",
            "• Consensus AI: 5 topic PDFs (182 unique DOIs)",
            "• Undermind Deep Search: 7 MDs (137 unique DOIs)",
            "• Combined archive: 333 DOIs + 45 non-DOI PMIDs",
            "• ClinicalTrials v2 (18 Dec 2026): 0 trials (2 runs)",
        ],
        fc="#eff6ff", ec="#1d4ed8", title_col="#1e3a8a", dy=4.4, fs=7.0
    )

    draw_panel(
        51.3, 53.5, 46.2, 36.2,
        "Unpreserved historical screening records",
        [
            "• Exact query dates & 54 overlapping Q4 PMIDs lost",
            "• Legacy T/A exclusion ledger (n = 134) not saved",
            "• 45/46 initial full-text exclusion keys not saved",
            "  (category sums kept; Kim 2012, PMID 22132887)",
            "• Earlier PRISMA totals not record-level auditable",
            "• Curated late exclusions: Table S2 (n = 76 reports)",
        ],
        fc="#fffbeb", ec="#d97706", title_col="#9a3412", dy=4.4, fs=7.0
    )

    ax.text(50, 48.8, "Final evidence sets verified against study-level extractions & full texts", ha="center", va="center", fontsize=8.6, fontweight="bold", color=INK)
    ax.annotate("", xy=(50, 44.2), xytext=(50, 47.2), arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.2))

    # Three Track boxes
    draw_panel(
        2.5, 20.0, 30.2, 23.8,
        "Track 1 | Murine challenge",
        [
            "21 peer-reviewed publications",
            "23 expts (50 active arms)",
            "N = 598 mice (289/402 vs 13/196)",
            "Pooled DL RR = 3.79 [2.69–5.34]",
            "Full PDFs audited (Zhu/Mansouri)",
        ],
        fc="#ecfdf5", ec="#0d9488", title_col="#0f766e", dy=3.55, fs=6.9
    )
    draw_panel(
        34.9, 20.0, 30.2, 23.8,
        "Track 2 | In silico MEVCs",
        [
            "22 peer-reviewed MEVC studies",
            "Author 7-domain rubric (0–14 pts)",
            "Mean 4.91 ± 2.00 (range 2–8)",
            "Descriptive appraisal only",
            "4 studies overlap with Track 1",
        ],
        fc="#eff6ff", ec="#1d4ed8", title_col="#1e3a8a", dy=3.55, fs=7.4
    )
    draw_panel(
        67.3, 20.0, 30.2, 23.8,
        "Track 3 | Regional cohorts",
        [
            "17 cohorts (12 Egypt, 5 MENA)",
            "1,724 analyzed isolates/episodes",
            "1,712 clinical + 12 environmental",
            "Unselected Egypt CRAB: 90.7%",
            "Ref. BMD colistin R (CLSI/EUCAST)",
        ],
        fc="#fef2f2", ec="#b91c1c", title_col="#991b1b", dy=3.55, fs=7.4
    )

    ax.plot([17.6, 17.6, 82.4, 82.4], [20.0, 16.5, 16.5, 20.0], color="#475569", lw=1.0)
    ax.plot([50, 50], [20.0, 16.5], color="#475569", lw=1.0)
    ax.annotate("", xy=(50, 13.6), xytext=(50, 16.5), arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.2))

    draw_panel(
        5.0, 2.0, 90.0, 11.4,
        "Unified included evidence corpus: 56 unique peer-reviewed publications",
        [
            "Four publications contribute to both Tracks 1 and 2 (Ren 2019; Akbari 2022; Jeffreys 2024; Prather 2026).",
            "Shows verified archive reconstruction and datasets; not a legacy PRISMA 2020 attrition diagram.",
        ],
        fc="#f8fafc", ec=INK, title_col=INK, dy=3.45, fs=7.5
    )
    return fig


# ---------------- FIGURE 2: Forest Plot (k=23) ----------------
LABEL = {
    "Singh": "Singh 2017 (rBamA; IN)", "Rasooli": "Rasooli 2020 (rOma87; IP)†", "Araujo": "Araujo 2021 (IB-rBamA; IP)",
    "Huang15": "Huang 2015 (Trx-OmpW; IP)", "Abdollahi": "Abdollahi 2023 (OmpW2; IN)†", "Zhu": "Zhu 2025 (rOmpW peptide; IT)",
    "Huang16": "Huang 2016 (Omp22; IP)", "Singh16": "Singh 2016 (FilF; IT)", "Garg": "Garg 2016 (NucAb; IT)",
    "Skern": "Skerniškytė 2019 (Blp1; IP)", "Behrouz": "Behrouz 2024 (FliC-Omp22; IP)", "FreitasAg": "de Freitas 2024a (AgNP; IP)",
    "FreitasAlum": "de Freitas 2024b (Alum; IP)", "Badmasti": "Badmasti 2015 (AbOmpA/Bap; IP)", "Mansouri": "Mansouri 2023 (Oma87/Bap; IP)‡",
    "Akbari": "Akbari 2022 (BauA/Omp34; IP)", "Chaud": "Chaudhuri 2022 (BauA loops; IP)", "Qamsari": "Qamsari 2020 (ZnuD loops; IP)",
    "Ren": "Ren 2019 (rMEP; IP)", "Hagag": "Hagag 2022 (Wza/YiaD; IP)", "Jeffreys": "Jeffreys 2024 (AMEV2; IN)",
    "Prather1": "Prather 2026, exp. 1 (AMEV; IP)", "Prather2": "Prather 2026, exp. 2 (AMEV; IP)",
}
GROUPS = [
    ("BamA / Oma87 single antigen", ["Singh", "Rasooli", "Araujo"]),
    ("OmpW proteins and synthetic peptide constructs", ["Huang15", "Abdollahi", "Zhu"]),
    ("Other single outer-membrane and surface antigens", ["Huang16", "Singh16", "Garg", "Skern", "Behrouz", "FreitasAg", "FreitasAlum"]),
    ("Multi-platform, chimeric and multivalent", ["Badmasti", "Mansouri", "Akbari", "Chaud", "Qamsari", "Ren", "Hagag", "Jeffreys", "Prather1", "Prather2"]),
]


def build_fig2():
    U = an.build(True); D = {u["exp"]: u for u in U}; P = an.pooled(U); R = an.pooled(U, True); k = len(U)
    wts = {u["exp"]: 100 * w / P["w"].sum() for u, w in zip(U, P["w"])}
    A = sum(u["a"] for u in U); n1 = sum(u["n1"] for u in U); C = sum(u["c"] for u in U); n2 = sum(u["n2"] for u in U)
    groups = [(t, [e for e in es if e in D]) for t, es in GROUPS]
    RH = 0.205; SH = 0.215; top = 0.66
    nrows = sum(len(e) for _, e in groups); H = top + len(groups) * SH + nrows * RH + 0.30 + 0.30 + 0.55 + 0.88
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
    XL = 0.07; XV = 2.55; XC = 3.46; XW = 4.07; F0, F1 = 4.32, 5.72; XR = 5.80; lo = np.log(0.2); hi = np.log(400)
    fx = lambda r: F0 + (np.log(r) - lo) / (hi - lo) * (F1 - F0)
    ax.add_patch(Rectangle((0.02, 0.03), W - 0.04, 0.50, fc=INK, ec="none"))
    hk = dict(color="white", fontweight="bold", va="center", fontsize=8)
    ax.text(XL, 0.28, "Experiment (antigen; route)", ha="left", **hk)
    ax.text(XV, 0.28, "Vaccinated\nn/N (%)", ha="center", linespacing=1.05, **hk)
    ax.text(XC, 0.28, "Control\nn/N (%)", ha="center", linespacing=1.05, **hk)
    ax.text(XW, 0.28, "Wt\n(%)", ha="center", linespacing=1.05, **hk)
    ax.text((F0 + F1) / 2, 0.28, "RR, log scale", ha="center", **hk)
    ax.text(XR, 0.28, "RR [95% CI]", ha="left", **hk)
    y = top; rows = []; ci = 0
    for title, es in groups:
        ax.add_patch(Rectangle((0.02, y), W - 0.04, SH - 0.01, fc="#e8eef7", ec="none", zorder=1))
        ax.text(XL, y + SH / 2 - 0.005, title, ha="left", va="center", fontweight="bold", color=INK, fontsize=8, zorder=3); y += SH
        for e in es:
            if ci % 2 == 1:
                ax.add_patch(Rectangle((0.02, y), W - 0.04, RH, fc="#f8fafc", ec="none", zorder=1))
            rows.append((e, y + RH / 2)); ci += 1; y += RH
    yo = y + 0.12; bot = yo + 0.27; ytop = top
    ax.add_patch(Rectangle((fx(np.exp(P["dl"][0])), ytop), fx(np.exp(P["dl"][1])) - fx(np.exp(P["dl"][0])), bot - ytop, fc="#cfe0fa", alpha=0.6, ec="none", zorder=1.5))
    ax.plot([fx(1)] * 2, [ytop, bot], color=SLATE, lw=1.0, ls=(0, (4, 2)), zorder=2.5)
    ax.plot([fx(np.exp(P["mu"]))] * 2, [ytop, bot], color="#b91c1c", lw=1.0, ls=(0, (1, 1.6)), zorder=2.6)
    for e, yy in rows:
        u = D[e]; w = wts[e]; rr = np.exp(u["y"]); se = u["v"] ** 0.5; l = np.exp(u["y"] - Z * se); h = np.exp(u["y"] + Z * se)
        ax.text(XL + 0.05, yy, LABEL[e], ha="left", va="center", zorder=3, color="#111827")
        ax.text(XV, yy, f"{u['a']}/{u['n1']} ({pct1(u['a'], u['n1'])})", ha="center", va="center", zorder=3, color="#111827")
        ax.text(XC, yy, f"{u['c']}/{u['n2']} ({pct1(u['c'], u['n2'])})", ha="center", va="center", zorder=3, color="#111827")
        ax.text(XW, yy, f"{w:.1f}", ha="center", va="center", zorder=3, color="#111827")
        ax.plot([fx(max(l, 0.2)), fx(min(h, 400))], [yy, yy], color=NAVY, lw=1.1, zorder=3)
        s = (0.045 + 0.05 * np.sqrt(w / 46.4)) / 2
        if u["c"] > 0:
            ax.add_patch(matplotlib.patches.Circle((fx(rr), yy), s * 1.05, fc=TEAL, ec=INK, lw=0.6, zorder=4))
        else:
            ax.add_patch(Rectangle((fx(rr) - s, yy - s), 2 * s, 2 * s, fc=BLUE, ec=INK, lw=0.6, zorder=4))
        ax.text(XR, yy, f"{rr:.2f} [{l:.2f}, {h:.2f}]", ha="left", va="center", zorder=3, color="#111827")
    ax.plot([0.02, W - 0.02], [yo, yo], color=INK, lw=1.0, zorder=3)
    ax.add_patch(Rectangle((0.02, yo + 0.01), W - 0.04, 0.26, fc="#eaf1fb", ec="none", zorder=1))
    yy = yo + 0.14; bk = dict(va="center", fontweight="bold", color=INK, zorder=3)
    ax.text(XL + 0.05, yy, f"Overall, random effects (DL), k = {k}", ha="left", **bk)
    ax.text(XV, yy, f"{A}/{n1} ({100*A/n1:.1f}%)", ha="center", **bk)
    ax.text(XC, yy, f"{C}/{n2} ({100*C/n2:.1f}%)", ha="center", **bk)
    ax.text(XW, yy, "100.0", ha="center", **bk)
    mu = np.exp(P["mu"]); l = np.exp(P["dl"][0]); h = np.exp(P["dl"][1]); dh = 0.07
    ax.add_patch(Polygon([[fx(l), yy], [fx(mu), yy - dh], [fx(h), yy], [fx(mu), yy + dh]], closed=True, fc="#b91c1c", ec=INK, lw=0.6, zorder=4))
    ax.text(XR, yy, f"{mu:.2f} [{l:.2f}, {h:.2f}]", ha="left", color="#b91c1c", fontweight="bold", va="center", zorder=3)
    ya = bot + 0.04; ax.plot([F0, F1], [ya, ya], color=INK, lw=0.8)
    for t in (1, 5, 25, 100):
        ax.plot([fx(t)] * 2, [ya, ya + 0.04], color=INK, lw=0.8)
        ax.text(fx(t), ya + 0.13, f"{t}", ha="center", va="center", color="#111827")
    ax.text(F0, ya + 0.30, "← Control", ha="left", va="center", color=INK, fontweight="bold")
    ax.text(F1, ya + 0.30, "Vaccine →", ha="right", va="center", color=INK, fontweight="bold")
    wte = sum(wts[u["exp"]] for u in U if u["c"] > 0); nec = sum(1 for u in U if u["c"] > 0)
    fy = ya + 0.54; fk = dict(ha="left", va="center", color="#374151")
    L = [
        f"Heterogeneity (DL): Q = {P['Q']:.2f}, df = {P['df']}, p = {P['pQ']:.2f}; I² = {P['I2']:.1f}%; τ² = {P['tau2']:.3f}. HKSJ 95% CI {np.exp(P['hk'][0]):.2f}–{np.exp(P['hk'][1]):.2f}; 95% PI {np.exp(P['pi'][0]):.2f}–{np.exp(P['pi'][1]):.2f}.",
        f"Risk difference: {100*R['mu']:+.1f} pp (HKSJ {100*R['hk'][0]:.1f} to {100*R['hk'][1]:.1f}); I² = {R['I2']:.1f}%. Circles: ec > 0 ({nec} experiments, {wte:.1f}% weight); Squares: ec = 0 (+0.5).",
        "† Control survival inferred from stated lethal dose. ‡ Mansouri 2023 (LD50; 45.7% DL weight) prints 100% vs 50% at n=14/group without x/n.",
    ]
    for i, t in enumerate(L):
        ax.text(XL, fy + i * 0.21, t, **fk)
    return fig


# ---------------- FIGURE 3: Antigen Subgroups & Head-to-Head ----------------
def build_fig3():
    U = an.build(True); V = an.platform_units(U); g = {}
    for x in V:
        g.setdefault(x["sub"], []).append(x)
    def stat(s):
        xs = g[s]; a = sum(x["a"] for x in xs); n = sum(x["n1"] for x in xs)
        if len(xs) > 1:
            q = an.pool([x["y"] for x in xs], [x["v"] for x in xs]); rr = np.exp(q["mu"]); lo, hi = np.exp(q["dl"])
        else:
            x = xs[0]; rr = np.exp(x["y"]); lo = np.exp(x["y"] - Z * x["v"] ** 0.5); hi = np.exp(x["y"] + Z * x["v"] ** 0.5)
        return dict(a=a, n=n, rr=rr, lo=lo, hi=hi, units=len(xs), arms=sum(x["arms"] for x in xs))
    order = [
        (an.S5, "Multivalent / chimeric", "#0f766e"),
        (an.S2, "BamA / Oma87", "#1d4ed8"),
        (an.S3, "OmpW (incl. peptide)*", "#2563eb"),
        (an.S1, "OmpA (0/2.33 split ctrl)", "#d97706"),
        (an.S4, "Other single antigens", "#475569"),
    ]
    gs = [an.pool([x["y"] for x in g[k]], [x["v"] for x in g[k]]) for k, _, _ in order if len(g[k]) > 1]
    mus = np.array([q["mu"] for q in gs]); ses = np.array([q["se"] for q in gs])
    w = 1 / ses ** 2; m = (w * mus).sum() / w.sum(); Qb = (w * (mus - m) ** 2).sum(); dfb = len(mus) - 1; pb = 1 - st.chi2.cdf(Qb, dfb)
    tot = 100 * sum(u["a"] for u in U) / sum(u["n1"] for u in U)
    H = 8.10; fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([2.05 / W, 5.30 / H, 4.9 / W, 2.30 / H]); ax.set_xlim(0, 152); ys = np.arange(5)[::-1]; ax.set_ylim(-0.55, 4.55)
    for y, (k, nm, col) in zip(ys, order):
        st_d = stat(k); pct = 100 * st_d["a"] / st_d["n"]
        ax.barh(y, pct, height=0.66, color=col, edgecolor=INK, lw=0.7, zorder=3)
        ax.text(pct + 2, y + 0.17, f"{pct:.1f}% ({st_d['a']}/{st_d['n']})", fontsize=8, fontweight="bold", va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=0.5, alpha=1.0))
        ax.text(pct + 2, y - 0.17, f"RR {st_d['rr']:.2f} [{st_d['lo']:.2f}–{st_d['hi']:.2f}]", fontsize=8, va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=0.5, alpha=1.0))
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{nm}\nk = {stat(k)['units']}, {stat(k)['arms']} arm{'s' if stat(k)['arms']>1 else ''}" for k, nm, _ in order], fontweight="bold", color=INK, linespacing=1.15)
    ax.axvline(tot, color="#b91c1c", ls="--", lw=1.2, zorder=5)
    ax.set_xlabel("Pooled vaccinated survival (%)", fontweight="bold", color=INK); ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.grid(axis="x", ls=":", color="#cbd5e1", zorder=0)
    ax.set_title(f"A  Antigen-platform subgroups ({len(V)} units, {sum(x['arms'] for x in V)} arms; shared controls split equally)\nBetween-platform Q = {Qb:.2f}, df = {dfb}, p = {pb:.2f} (excluding OmpA, k = 1)", fontweight="bold", color=INK, fontsize=8.5, loc="left", x=-0.41)
    ax.legend(handles=[Line2D([0], [0], color="#b91c1c", ls="--", lw=1.2, label=f"Overall vaccinated survival ({tot:.1f}%)")], loc="upper center", frameon=False, bbox_to_anchor=(0.45, -0.22))
    fig.text(0.03, 4.18 / H, "*OmpW includes Zhu 2025 synthetic OmpW multi-epitope peptide; omitting Zhu 2025 gives full-length\n  OmpW (k = 2): 22/22 (100.0%), RR 5.89 [1.66–20.89].", fontsize=7.8, color="#374151", va="top", linespacing=1.25)

    bx = fig.add_axes([0.62 / W, 0.70 / H, 6.4 / W, 2.40 / H])
    data = [
        ("Badmasti 2015\nAbOmpA+Bap", (7, 7), (5, 7), (3, 7)), ("Akbari 2022\nBauA+Omp34", (5, 7), (3, 7), (3, 7)),
        ("Qamsari 2020\n4-loop ZnuD", (8, 8), (5, 8), (2, 6)), ("Hagag 2022\nWza+YiaD", (10, 10), (7, 10), (6, 10)),
        ("Mansouri 2023\nOma87+Bap", (14, 14), (14, 14), (14, 14)), ("Chaudhuri 2022\nMulti-loop BauA", (5, 6), (6, 6), (3, 6)),
        ("Behrouz 2024†\nFliC–Omp22", (6, 8), (3, 8), None),
    ]
    cols = ["#0f766e", "#3b82f6", "#cbd5e1"]; w = 0.27
    for i, (lab, m_, b_, l_) in enumerate(data):
        for j, v in enumerate((m_, b_, l_)):
            if v is None:
                continue
            p = 100 * v[0] / v[1]; x = i + (j - 1) * w
            bx.bar(x, p, width=w, color=cols[j], edgecolor=INK, lw=0.7, zorder=3, hatch=["", "///", "\\\\"][j])
            if lab.startswith("Mansouri"):
                continue
            bx.text(x, p + 2, f"{v[0]}/{v[1]}", ha="center", va="bottom", fontsize=8, fontweight="bold" if j == 0 else "normal", color="#111827")
    bx.text(4, 103.5, "all arms 14/14", ha="center", va="bottom", fontweight="bold")
    bx.set_xticks(range(len(data))); bx.set_xticklabels([d[0] for d in data], linespacing=1.1)
    bx.set_ylim(0, 132); bx.set_yticks(range(0, 101, 20)); bx.set_ylabel("Survival (%)", fontweight="bold", color=INK); bx.grid(axis="y", ls=":", color="#cbd5e1", zorder=0)
    bx.set_title("B  Matched within-study comparisons (5–14 mice per arm)\n†Behrouz: FliC carrier protein; multivalent higher in 4 of 6 multi-antigen studies", fontweight="bold", color=INK, fontsize=8.5, loc="left")
    bx.legend(handles=[Patch(fc=c, ec=INK, hatch=h_, label=l) for c, h_, l in zip(cols, ["", "///", "\\\\"], ["Multivalent / fusion", "Best single arm", "Lowest single arm"])], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0))
    return fig


# ---------------- FIGURE 4: LOO ----------------
def build_fig4():
    U = an.build(True); P = an.pooled(U)
    L = []
    for p in dict.fromkeys(u["pub"] for u in U):
        q = an.pooled([u for u in U if u["pub"] != p])
        L.append((p, np.exp(q["mu"]), np.exp(q["dl"][0]), np.exp(q["dl"][1]), np.exp(q["hk"][0]), np.exp(q["hk"][1])))
    L = sorted(L, key=lambda x: x[1]); n = len(L); mu = np.exp(P["mu"]); lo, hi = np.exp(P["dl"])
    NAME = {"Prather 2026": "Prather 2026 (2 expts)", "Freitas 2024": "de Freitas 2024 (2 expts)", "Skerniskyte 2019": "Skerniškytė 2019"}
    H = 1.05 + 0.2 * n + 0.2 + 0.8
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([1.62 / W, 1.05 / H, 3.55 / W, (0.2 * n + 0.2) / H])
    ax.set_xscale("log"); ax.set_xlim(0.85, 12.5); ys = np.arange(n)[::-1]; ax.set_ylim(-0.7, n - 0.3)
    ax.axvspan(lo, hi, color=SKY, zorder=0); ax.axvline(1, color=SLATE, ls=":", lw=1.0, zorder=1); ax.axvline(mu, color="#b91c1c", ls="--", lw=1.1, zorder=2)
    for y, (p, rr, d0, d1, h0, h1) in zip(ys, L):
        ax.plot([h0, h1], [y, y], color="#94a3b8", lw=3.4, solid_capstyle="butt", zorder=3)
        ax.plot([d0, d1], [y, y], color=BLUE, lw=1.2, zorder=4)
        ax.plot(rr, y, "o", color=INK, ms=4.2, zorder=5)
        ax.text(1.04, y, f"{rr:.2f} [{h0:.2f}–{h1:.2f}]", transform=ax.get_yaxis_transform(), va="center", ha="left")
    ax.set_yticks(ys); ax.set_yticklabels([NAME.get(p, p) for p, *_ in L]); ax.tick_params(axis="y", length=0)
    tk = [1, 2, 3, 5, 7, 10]; ax.xaxis.set_major_locator(FixedLocator(tk)); ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in tk])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="x", ls=":", color="#cbd5e1", lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel("Pooled RR (DL) after omitting the publication (log scale)", fontweight="bold", color=INK)
    rmin = min(x[1] for x in L); rmax = max(x[1] for x in L); lowh = min(x[4] for x in L)
    fig.text(0.03, 1 - 0.1 / H, f"Leave-one-publication-out analysis, {n} publications\nAll {n} iterations remain > 1: RR {rmin:.2f}–{rmax:.2f}; lowest HKSJ lower bound {lowh:.2f}", ha="left", va="top", fontweight="bold", color=INK, fontsize=8.5, linespacing=1.25)
    ax.text(1.04, 1.012, "RR [HKSJ 95% CI]", transform=ax.transAxes, ha="left", va="bottom", fontweight="bold", color=INK)
    hs = [Patch(fc=SKY, label=f"Full-data Wald 95% CI ({lo:.2f}–{hi:.2f})"), Line2D([0], [0], color="#b91c1c", ls="--", lw=1.1, label=f"Full-data pooled RR = {mu:.2f}"), Line2D([0], [0], color="#94a3b8", lw=3.4, label="HKSJ 95% CI"), Line2D([0], [0], color=BLUE, lw=1.2, label="Wald 95% CI"), Line2D([0], [0], color=SLATE, ls=":", lw=1.0, label="Null (RR = 1)")]
    fig.legend(handles=hs, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
    return fig


# ---------------- FIGURE 5: Funnel + Peters/Harbord & SYRCLE (incl Mansouri PDF finding) ----------------
def build_fig5():
    U = an.build(True); P = an.pooled(U); k = len(U)
    y = np.array([u["y"] for u in U]); se = np.array([u["v"] for u in U]) ** 0.5; ec = np.array([u["c"] > 0 for u in U])
    a, sei, _, pe = an.egger(U); ph = an.peters_and_harbord(U)
    sl = st.linregress(1 / se, y / se); mu = P["mu"]
    H = 8.15; fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.75 / W, 4.95 / H, 3.85 / W, 2.85 / H]); ax.set_xlim(-1.8, 4.5); ax.set_ylim(1.6, 0)
    ses = np.array([0, 1.6]); ax.fill_betweenx(ses, mu - 1.96 * ses, mu + 1.96 * ses, color="#eff6ff", zorder=0)
    ax.plot(mu - 1.96 * ses, ses, color="#93c5fd", lw=1.0, zorder=1); ax.plot(mu + 1.96 * ses, ses, color="#93c5fd", lw=1.0, zorder=1)
    ax.axvline(0, color=SLATE, ls=":", lw=1.0, zorder=1); ax.axvline(mu, color="#b91c1c", ls="--", lw=1.2, zorder=2)
    s0 = np.array([se.min() - 0.04, se.max() + 0.06]); ax.plot(sl.slope + a * s0, s0, color="#d97706", lw=1.6, ls="-.", zorder=3)
    ax.scatter(y[~ec], se[~ec], s=26, c=BLUE, edgecolor=INK, lw=0.6, zorder=4, marker="s")
    ax.scatter(y[ec], se[ec], s=34, c=TEAL, edgecolor=INK, lw=0.6, zorder=4, marker="o")
    ax.set_xlabel("ln(RR)", fontweight="bold", color=INK); ax.set_ylabel("SE of ln(RR), inverted", fontweight="bold", color=INK)
    pt = "p < 0.0001" if pe < 1e-4 else f"p = {pe:.4f}"
    fig.text(0.03, 1 - 0.12 / H, f"A  Funnel plot and small-study tests (k = {k} experiments)", fontweight="bold", color=INK, fontsize=8.5, va="top")
    hs = [Patch(fc="#eff6ff", ec="#93c5fd", label="Pseudo 95% limits"), Line2D([0], [0], color="#b91c1c", ls="--", lw=1.2, label=f"Pooled ln(RR) = {mu:.2f}"), Line2D([0], [0], color=SLATE, ls=":", lw=1.0, label="Null, ln(RR) = 0"), Line2D([0], [0], color="#d97706", ls="-.", lw=1.6, label="Egger regression (artifactual)"), Line2D([0], [0], marker="s", color="w", mfc=BLUE, mec=INK, ms=5, label=f"ec = 0 (+0.5 corr.), k = {int((~ec).sum())}"), Line2D([0], [0], marker="o", color="w", mfc=TEAL, mec=INK, ms=5.5, label=f"ec > 0, k = {int(ec.sum())}")]
    ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=8)
    fig.text(4.78 / W, 4.95 / H + 0.04, f"Egger intercept {a:.2f} (SE {sei:.2f}, {pt})\nPeters regression: p = {ph['peters_p']:.2f} (n.s.)\nHarbord score test: p = {ph['harbord_p']:.2f} (n.s.)", fontsize=8, va="bottom", color="#111827", linespacing=1.3)

    n1, n2 = 15, 21
    # Note: attrition/group-n has 4 unreconciled (Qamsari, Ren, Abdollahi, Mansouri) + 1 cross-figure partition (Zhu 3+6+6=15)
    rows = [
        ("Mouse strain and sex stated", n1, 15, 0),
        ("Follow-up duration stated", n2, 20, 0),
        ("Ethics committee approval", n2, 19, 0),
        ("Mouse age stated", n1, 13, 0),
        ("Ethics protocol number stated", n2, 12, 0),
        ("Humane endpoints described", n1, 3, 0),
        ("Random allocation mentioned*", n2, 3, 0),
        ("Blinded histopathology assessment", n2, 2, 0),
        ("Random outcome selection", n1, 1, 0),
        ("Group-n / sacrifice reconciliation†", n1, 0, 5),
        ("Allocation concealment", n2, 0, 0),
        ("Caregiver / investigator blinding", n2, 0, 0),
        ("Random housing / baseline / power", n1, 0, 0),
    ]
    bx = fig.add_axes([3.05 / W, 1.12 / H, 3.90 / W, 2.75 / H]); nr = len(rows)
    for i, (lab, n, rep, red) in enumerate(rows):
        pr = 100 * rep / n; pred = 100 * red / n
        bx.barh(i, pr, height=0.66, color="#2563eb", edgecolor=INK, lw=0.6, zorder=3)
        bx.barh(i, 100 - pr - pred, left=pr, height=0.66, color="#fde68a", edgecolor=INK, lw=0.6, zorder=3)
        if red:
            bx.barh(i, pred, left=100 - pred, height=0.66, color="#7c3aed", edgecolor=INK, lw=0.6, zorder=3, hatch="///")
    bx.set_yticks(range(nr)); bx.set_yticklabels([f"{l} (n = {n})" for l, n, _, _ in rows]); bx.invert_yaxis(); bx.set_xlim(0, 100); bx.set_ylim(nr - 0.4, -0.6); bx.tick_params(axis="y", length=0)
    bx.set_xlabel("Appraised publications (%)", fontweight="bold", color=INK)
    fig.text(0.03, 4.22 / H, f"B  SYRCLE risk-of-bias and reporting audit (*sequence-generation method in 0 of {n2})", fontweight="bold", color=INK, fontsize=8.5, va="top")
    fig.text(0.03, 0.56 / H, "†Group-n flags: 4 unreconciled (Qamsari, Ren, Abdollahi, Mansouri 14 vs 24h/48h sacrifices) + 1 cross-figure partition (Zhu 3+6+6=15).", fontsize=8.0, color="#374151")
    hs2 = [Patch(fc="#2563eb", ec=INK, label="Explicitly reported"), Patch(fc="#fde68a", ec=INK, label="Unclear / not stated"), Patch(fc="#7c3aed", ec=INK, hatch="///", label="Group-n / sacrifice flag")]
    fig.legend(handles=hs2, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.01), fontsize=8, columnspacing=1.2, handlelength=1.4)
    return fig


# ---------------- FIGURE 6: Subgroups + Expanded Estimator/Sensitivity Forest ----------------
def build_fig6():
    U = an.build(True); P = an.pooled(U); k = len(U); mu = np.exp(P["mu"])
    y23 = [u["y"] for u in U]; v23 = [u["v"] for u in U]
    reml = an.pool_reml(y23, v23); sj = an.pool_sj(y23, v23)
    H = 8.70; fig = plt.figure(figsize=(W, H))

    ax = fig.add_axes([2.85 / W, 6.13 / H, 2.25 / W, 2.15 / H]); ax.set_xscale("log"); ax.set_xlim(0.75, 130)
    def qbetween(gs):
        mus = np.array([g["mu"] for g in gs]); ses = np.array([g["se"] for g in gs]); w = 1 / ses ** 2; m = (w * mus).sum() / w.sum()
        Q = (w * (mus - m) ** 2).sum(); df = len(mus) - 1; return Q, df, 1 - st.chi2.cdf(Q, df)
    gs = []; rows = []
    for r, nm in (("IP", "Intraperitoneal (k = %d)"), ("IN", "Intranasal (k = %d)"), ("IT", "Intratracheal (k = %d)")):
        us = [u for u in U if u["route"] == r]; q = an.pooled(us); gs.append(q); rows.append((nm % len(us), q))
    Qr = qbetween(gs); ga = []; arows = []
    for key, nm in (("Alum", "Alum (k = %d)"), ("Freund", "Freund's adjuvant (k = %d)"), (("Other", "None"), "Other / none (k = %d)")):
        us = [u for u in U if (u["adj"] in key if isinstance(key, tuple) else u["adj"] == key)]; q = an.pooled(us); ga.append(q); arows.append((nm % len(us), q))
    Qa = qbetween(ga)
    ax.set_ylim(7.6, -0.8); ax.axvline(1, color=SLATE, ls=":", lw=1.0, zorder=1); ax.axvline(mu, color="#b91c1c", ls="--", lw=1.1, zorder=2)
    for (nm, q), y in list(zip(rows, [1, 2, 3])) + list(zip(arows, [5, 6, 7])):
        ax.plot([np.exp(q["dl"][0]), np.exp(q["dl"][1])], [y, y], color=BLUE, lw=1.5, zorder=3); ax.plot(np.exp(q["mu"]), y, "s", color=TEAL, mec=INK, ms=5.2, zorder=4)
        ax.text(-0.04, y, nm, transform=ax.get_yaxis_transform(), ha="right", va="center")
        ax.text(1.04, y, f"{np.exp(q['mu']):.2f} [{np.exp(q['dl'][0]):.2f}–{np.exp(q['dl'][1]):.2f}]", transform=ax.get_yaxis_transform(), ha="left", va="center")
    ax.text(-0.04, 0, f"By challenge route (Q = {Qr[0]:.2f}, p = {Qr[2]:.2f})", transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold", color=INK)
    ax.text(-0.04, 4, f"By adjuvant class (Q = {Qa[0]:.2f}, p = {Qa[2]:.2f})", transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold", color=INK)
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 25, 75])); ax.xaxis.set_major_formatter(FixedFormatter(["1", "2", "5", "10", "25", "75"])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks([]); ax.grid(axis="x", ls=":", color="#cbd5e1", lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel("Subgroup pooled RR [95% Wald CI]", fontweight="bold", color=INK)
    fig.text(0.03, 1 - 0.10 / H, "A  Subgroups by challenge route and adjuvant class", fontweight="bold", color=INK, fontsize=8.5, va="top")
    fig.text(0.03, 5.47 / H, "Note: Adjuvant subgroups sum to k = 22 (7 + 10 + 5); Zhu 2025 (mixed adjuvant arms) is excluded.", fontsize=8, color="#374151", va="center")

    # Panel B
    bx = fig.add_axes([2.85 / W, 0.90 / H, 2.25 / W, 4.08 / H]); bx.set_xscale("log"); bx.set_xlim(0.9, 45)
    def row_hksj(us):
        q = an.pooled(us); r = an.pooled(us, True); return np.exp(q["mu"]), (np.exp(q["hk"][0]), np.exp(q["hk"][1])), 100 * r["mu"]
    inf = [u for u in U if u["exp"] not in ("Rasooli", "Abdollahi")]
    ip = [u for u in U if u["route"] == "IP"]; ng = [u for u in U if u["exp"] != "Garg"]; ecp = [u for u in U if u["c"] > 0]
    fu = [u for u in U if u["exp"] not in ("Rasooli", "Mansouri", "Abdollahi")]
    U_zhu_ns = an.build(True, {"Zhu": lambda r: (r[0], r[1], r[2], r[3], r[4], 0, 6)})
    U_hag_sum = an.build(True, {"Hagag": lambda r: (r[0], r[1], r[2], r[3], r[4], 6, 30)})
    U_m8 = an.build(True, {"Mansouri": lambda r: (r[0], r[1], r[2], r[3], [(a_[0], a_[1], 8, 8) for a_ in r[4]], 4, 8)})
    mhr, mhc = an.mh(U, True)
    L = [np.exp(an.pooled([u for u in U if u["pub"] != p])["mu"]) for p in dict.fromkeys(u["pub"] for u in U)]
    items = [
        (f"Primary DL + HKSJ (k = {k}, N = 598)", *row_hksj(U), "prim"),
        (f"REML random effects (τ² = {reml['tau2']:.2f})", reml["RR"], reml["hksj"], None, "est"),
        (f"Sidik–Jonkman RE (τ² = {sj['tau2']:.2f})", sj["RR"], sj["hksj"], None, "est"),
        ("Mantel–Haenszel (k = 23)", mhr, mhc, None, "fe"),
        ("Zhu saline-only control (0/6, N = 592)", *row_hksj(U_zhu_ns), "sens"),
        ("Hagag summed controls (6/30, N = 618)", *row_hksj(U_hag_sum), "sens"),
        ("Omit inferred controls (k = 21)", *row_hksj(inf), "sens"),
        ("IP challenge only (k = 17)", *row_hksj(ip), "sens"),
        ("Omit Garg 2016 (k = 22)", *row_hksj(ng), "sens"),
        ("Follow-up ≥ 7 days (k = 20)", *row_hksj(fu), "sens"),
        ("Surviving controls only (k = 4)", *row_hksj(ecp), "sens"),
        ("Mansouri n = 8/group check (k = 23)", *row_hksj(U_m8), "sens"),
        ("Omit Zhu 2025 peptide (k = 22)", *row_hksj(an.build(False)), "sens"),
        ("Leave-one-out range (21 pubs)", None, (min(L), max(L)), None, "loo"),
    ]
    nI = len(items); bx.set_ylim(nI - 0.4, -0.6)
    bx.axvspan(np.exp(P["hk"][0]), np.exp(P["hk"][1]), color=SKY, zorder=0); bx.axvline(1, color=SLATE, ls=":", lw=1.0); bx.axvline(mu, color="#b91c1c", ls="--", lw=1.1)
    for y, (lbl, pt, ci, rd, kind) in enumerate(items):
        if kind == "loo":
            bx.plot(ci, [y, y], color=ORANGE, lw=1.5, zorder=3); bx.plot(ci, [y, y], "^", color=ORANGE, ms=4.6, mec=INK, mew=0.4, zorder=4); txt = f"{ci[0]:.2f} to {ci[1]:.2f}"
        else:
            col = "#b91c1c" if kind == "prim" else (TEAL if kind == "est" else NAVY)
            bx.plot(ci, [y, y], color=col, lw=1.5, zorder=3)
            bx.plot(pt, y, "D" if kind == "prim" else ("s" if kind == "est" else "o"), color=col, ms=4.8, mec=INK, mew=0.4, zorder=4)
            txt = f"{pt:.2f} [{ci[0]:.2f}–{ci[1]:.2f}]" + (f" ({rd:+.1f} pp)" if rd is not None else "")
        bx.text(1.04, y, txt, transform=bx.get_yaxis_transform(), va="center", ha="left")
        bx.text(-0.04, y, lbl, transform=bx.get_yaxis_transform(), ha="right", va="center")
    bx.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20])); bx.xaxis.set_major_formatter(FixedFormatter(["1", "2", "5", "10", "20"])); bx.xaxis.set_minor_formatter(NullFormatter())
    bx.set_yticks([]); bx.grid(axis="x", ls=":", color="#cbd5e1", lw=0.7); bx.set_axisbelow(True)
    bx.set_xlabel("Pooled RR [95% HKSJ or Wald CI]", fontweight="bold", color=INK)
    fig.text(0.03, 5.22 / H, "B  Estimator and sensitivity analyses (risk difference in pp where applicable)", fontweight="bold", color=INK, fontsize=8.5, va="top")
    hs = [Patch(fc=SKY, label=f"Primary HKSJ 95% CI ({np.exp(P['hk'][0]):.2f}–{np.exp(P['hk'][1]):.2f})"), Line2D([0], [0], color="#b91c1c", ls="--", lw=1.1, label=f"Primary pooled RR = {mu:.2f}")]
    fig.legend(handles=hs, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.48, 0.0))
    return fig


# ---------------- FIGURE 7, 8, 9 (imported from local code modules + BMD ISO fix in F9) ----------------
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
import fF7, fF8


def build_fig9():
    DATA = [("OmpA / Omp38", 3, 9), ("BamA / Oma87", 5, 4), ("Omp34 / CarO / Omp33-36", 1, 8), ("NucAb", 4, 4), ("BauA", 3, 3), ("TonB / TonB-rec.", 2, 4), ("Bap / Blp1 / Blp2", 4, 1), ("ZnuD", 3, 2), ("FilF", 2, 3), ("OmpW", 3, 2), ("Omp22", 2, 1), ("LptD / LptE", 0, 2), ("OmpK", 0, 2)]
    BMD = [("Fam, Gamal 2020 (Egypt CRAB; CLSI/EUCAST)", 9, 17), ("Seleim 2022 (Egypt, 65% ICU; EUCAST)", 49, 100), ("Abdulzahra 2018 (Egypt CRAB; CLSI)", 2, 40), ("Boral 2019 (Türkiye, 10-center MDR; CLSI)", 2, 172)]
    NON = [("Hafiz 2023 (Saudi ICU; disk / BD Phoenix)", 15.0, None, 115), ("El-Masry 2018 (Egypt ICU; VITEK-2 / disk)", None, 1, 22), ("Alkasaby & Zaki 2017 (Egypt ICU; E-test)", None, 9, 280), ("Itani 2023 (Lebanon; disk diffusion)", None, 0, 111), ("Benmahmod 2019 (Egypt; disk diffusion)", None, 0, 50), ("Fouad 2013 (Egypt CRAB; method NR)", None, 0, 39)]
    H = 8.95; fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([1.95 / W, 5.00 / H, 4.6 / W, 3.45 / H]); n = len(DATA); ax.set_ylim(n - 0.5, -0.5); ax.set_xlim(0, 10.5); h = 0.36
    for i, (nm, a, b) in enumerate(DATA):
        ax.barh(i - h / 2 - 0.01, a, height=h, color=BLUE, edgecolor=INK, lw=0.5, zorder=3)
        ax.barh(i + h / 2 + 0.01, b, height=h, color=TEAL, edgecolor=INK, lw=0.5, zorder=3, hatch="\\\\\\\\")
        ax.text(a + 0.12, i - h / 2 - 0.01, str(a), va="center", ha="left", fontweight="bold", color=INK)
        ax.text(b + 0.12, i + h / 2 + 0.01, str(b), va="center", ha="left", fontweight="bold", color=INK)
        ax.text(-0.015, i, nm, transform=ax.get_yaxis_transform(), va="center", ha="right", fontweight="bold", color=INK)
    ax.set_yticks([]); ax.set_xticks(range(0, 11, 2)); ax.grid(axis="x", ls=":", color="#cbd5e1", lw=0.7); ax.set_axisbelow(True)
    ax.set_xlabel("Number of included publications evaluating the target", fontweight="bold", color=INK)
    fig.text(0.03, 1 - 0.08 / H, "A  Candidate antigen representation across Tracks 1 and 2", fontweight="bold", color=INK, fontsize=8.5, va="top")
    fig.text(0.03, 1 - 0.28 / H, "Counts reflect monovalent targets and constituent antigens/peptides inside multivalent constructs", color=INK, fontsize=8, va="top")
    fig.legend(handles=[Patch(fc=BLUE, ec=INK, lw=0.5, label="Track 1: in vivo survival (21 publications)"), Patch(fc=TEAL, ec=INK, lw=0.5, hatch="\\\\\\\\", label="Track 2: in silico MEVC (22 publications)")], loc="upper center", bbox_to_anchor=(0.5, 4.55 / H), ncol=2, frameon=False, columnspacing=1.5)
    fig.text(0.03, 4.18 / H, "Note: BamA/Oma87 has k = 4 subgroup units in Table 2 plus pBamA in Prather 2026 (rAMEV1) = 5 publications; OmpA/Omp38 = 3.", va="center", color=INK)

    bx = fig.add_axes([3.12 / W, 0.95 / H, 3.00 / W, 2.55 / H]); bx.set_xlim(0, 62)
    rows = [("h", "Reference broth microdilution (BMD; CLSI / EUCAST per cohort)")] + [("b",) + r for r in BMD] + [("s",)] + [("h", "Non-reference or unresolved methods (not comparable to BMD)")] + [("n",) + r for r in NON]
    bx.set_ylim(len(rows) - 0.5, -0.5)
    for i, r in enumerate(rows):
        if r[0] == "h":
            bx.text(0.0, i, r[1], transform=bx.get_yaxis_transform(), va="center", ha="left", fontweight="bold", color=INK, zorder=5); continue
        if r[0] == "s":
            continue
        if r[0] == "b":
            _, l, x, N = r; p = 100 * x / N; col = PURPLE; txt = f"{p:.1f}% ({x}/{N})"; hat = None
        else:
            _, l, p, x, N = r
            if x is not None:
                p = 100 * x / N; txt = f"{p:.1f}% ({x}/{N})"
            else:
                txt = f"{p:.1f}% (N = {N}; n NR)"
            col = ORANGE; hat = "////"
        bx.barh(i, max(p, 0.35), height=0.68, color=col, edgecolor=INK, lw=0.5, zorder=3, hatch=hat)
        bx.text(p + 1.0 if p > 0.35 else 1.6, i, txt, va="center", ha="left", fontweight="bold", color=INK)
        bx.text(-0.02, i, l, transform=bx.get_yaxis_transform(), va="center", ha="right")
    bx.set_yticks([]); bx.set_xticks(range(0, 61, 10)); bx.grid(axis="x", ls=":", color="#cbd5e1", lw=0.7); bx.set_axisbelow(True)
    bx.set_xlabel("Reported colistin resistance (%)", fontweight="bold", color=INK)
    fig.text(0.03, 3.84 / H, "B  Colistin resistance in Track 3 cohorts by susceptibility-testing method", fontweight="bold", color=INK, fontsize=8.5, va="top")
    fig.text(0.03, 0.40 / H, "CLSI/EUCAST BMD methodology aligns with ISO 20776-1; primary studies explicitly cite CLSI or EUCAST.", va="center", color=INK)
    fig.text(0.03, 0.18 / H, "CRAB, carbapenem-resistant A. baumannii; NR, not reported; min-width bar = 0.0%.", va="center", color=INK)
    return fig


if __name__ == "__main__":
    print("F1:", save_600(build_fig1(), "Figure_1"))
    print("F2:", save_600(build_fig2(), "Figure_2"))
    print("F3:", save_600(build_fig3(), "Figure_3"))
    print("F4:", save_600(build_fig4(), "Figure_4"))
    print("F5:", save_600(build_fig5(), "Figure_5"))
    print("F6:", save_600(build_fig6(), "Figure_6"))
    fig7, _ = fF7.fig7(); print("F7:", save_600(fig7, "Figure_7"))
    fig8 = fF8.fig8(); print("F8:", save_600(fig8, "Figure_8"))
    print("F9:", save_600(build_fig9(), "Figure_9"))
