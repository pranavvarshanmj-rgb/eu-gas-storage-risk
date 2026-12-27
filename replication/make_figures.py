"""Draws the three figures of the paper from data/ and results/ (run gas_model.py first)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import gaussian_kde

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gas_model as gm

FIG = HERE.parent / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["TeX Gyre Termes", "Times New Roman", "Nimbus Roman", "Liberation Serif", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 9, "axes.titlelocation": "left",
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .7, "pdf.fonttype": 42, "legend.frameon": False})
BLUE, ORANGE, GREY, DARK = "#1F4E79", "#C8641B", "#8A8A8A", "#222222"


def letter(ax, s):
    ax.text(-0.16, 1.05, s, transform=ax.transAxes, fontweight="bold", fontsize=10)


def figure1(I):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.3), gridspec_kw=dict(width_ratios=[1.35, 1]))
    im = I.imp.copy()
    lng, pipe = im.russia_lng, im.russia_all - im.russia_lng
    x = im.index.to_timestamp()
    a.bar(x, pipe, width=27, color=BLUE, label="Pipeline")
    a.bar(x, lng, width=27, bottom=pipe, color=ORANGE, label="LNG")
    a.set_ylabel("Russian gas imports\n(TWh per month)")
    a.set_xlim(x[0] - pd.Timedelta(days=25), x[-1] + pd.Timedelta(days=25))
    a.xaxis.set_major_locator(matplotlib.dates.YearLocator())
    a.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%Y"))
    a.legend(loc="upper right", handlelength=1.2)
    letter(a, "a")
    for (t0, t1), col, mk, lab in ((("2015-01", "2021-06"), GREY, "o", "2015 to mid-2021"), (("2023-01", "2025-12"), BLUE, "^", "2023 to 2025")):
        ix = pd.period_range(t0, t1, freq="M")
        h, y = I.H.loc[ix].values / gm.days(ix), I.C.loc[ix].values / gm.days(ix)
        f = sm.OLS(y, sm.add_constant(h)).fit()
        b.plot(h, y, mk, ms=3.6, color=col, alpha=.75, mec="none", label=lab)
        g = np.array([0, 18.6])
        b.plot(g, f.params[0] + f.params[1] * g, color=col, lw=1.3)
    b.set_xlabel("Heating degree days per day")
    b.set_ylabel("Gas consumption (TWh/day)")
    b.set_yticks([5, 10, 15, 20])
    b.set_xlim(-.5, 19.8); b.set_ylim(4, 21)
    b.legend(loc="upper left", handletextpad=.2)
    letter(b, "b")
    fig.tight_layout(w_pad=1.6)
    fig.savefig(FIG / "fig1_exposure.pdf"); fig.savefig(FIG / "fig1_exposure.png", dpi=200); plt.close(fig)


def figure2(I):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.4), gridspec_kw=dict(width_ratios=[1.5, 1]))
    cases = [("No ban", 0., GREY, "-"), ("Ban, half recovered", .5, BLUE, "-"), ("Ban, none recovered", 1., ORANGE, "--")]
    g = np.linspace(0, 60, 400)
    top = 0
    for nm, s, col, ls in cases:
        p, _ = gm.end_march(I, s * I.RL, floor=-np.inf)
        d = gaussian_kde(p[:40000], bw_method=.28)(g)
        top = max(top, d.max())
        a.plot(g, d, color=col, ls=ls, lw=1.6, label=nm)
    a.axhline(0, color=DARK, lw=.7)
    a.spines["bottom"].set_visible(False)
    a.set_ylim(0, 1.08 * top); a.set_xlim(0, 66); a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.set_xlabel("EU gas storage on 31 March 2027 (% full)")
    a.set_ylabel("Probability density")
    a.legend(loc="upper right", bbox_to_anchor=(1.04, 1.08), handlelength=1.8)
    a.text(-0.04, 1.04, "a", transform=a.transAxes, fontweight="bold", fontsize=10)
    d = pd.read_csv(gm.OUT / "end_march_2027.csv")
    ys = {"tight": 2, "middle": 1, "ample": 0}
    for (nm, _, col, _), key, mk in zip(cases, ("no ban", "ban, half recovered", "ban, none recovered"), "osD"):
        s = d[(d.case == key) & (d.regime != "all")]
        b.plot(s.lt20, [ys[r] for r in s.regime], mk, color=col, ms=6, mfc="white" if mk == "o" else col, mew=1.3, label=nm)
    for r, y in ys.items():
        s = d[(d.regime == r)]
        b.plot([s.lt20.min(), s.lt20.max()], [y, y], color=GREY, lw=.8, zorder=0)
    top3 = d[(d.regime == "tight")].lt20.values
    for v, t in zip(top3, ("no ban", "half", "none")):
        b.text(v, 2.2, t, ha="center", va="bottom", fontsize=8, color=DARK)
    b.set_yticks([2, 1, 0]); b.set_yticklabels(["Tight\nLNG", "Middle", "Ample\nLNG"]); b.set_ylim(-.6, 2.5)
    b.set_xlim(0, 70); b.set_xlabel("Chance of ending March\nbelow 20% full (%)")
    b.grid(axis="x", color="#E3E3E3", lw=.6); b.set_axisbelow(True)
    b.text(-0.16, 1.04, "b", transform=b.transAxes, fontweight="bold", fontsize=10)
    fig.tight_layout(w_pad=1.4)
    fig.savefig(FIG / "fig2_end_of_winter.pdf"); fig.savefig(FIG / "fig2_end_of_winter.png", dpi=200); plt.close(fig)


def figure3():
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.4), gridspec_kw=dict(width_ratios=[1.15, 1]))
    p = pd.read_csv(gm.OUT / "programme_policy.csv")
    for r, col, mk, lab in (("ample", GREY, "o", "Ample LNG"), ("middle", BLUE, "^", "Middle"), ("tight", ORANGE, "s", "Tight LNG")):
        s = p[p.regime == r]
        a.plot(s.S1, s.S3, mk, ms=2.8, color=col, alpha=.55, mec="none", label=lab)
    for y, t in ((90, "90% target"), (75, "75% legal floor")):
        a.axhline(y, color=DARK, lw=.8, ls=(0, (4, 3)))
        a.text(8.6, y + .8, t, ha="left", va="bottom", fontsize=8)
    a.set_xlim(8, 61); a.set_ylim(48, 100)
    a.set_xlabel("Storage on 31 March 2027 (% full)"); a.set_ylabel("Cost-minimising storage,\n1 October 2027 (% full)")
    a.legend(loc="lower right", markerscale=1.8, handletextpad=.1)
    letter(a, "a")
    d = pd.read_csv(gm.OUT / "programme_replications.csv")
    base = d[d.case == "legislated"].set_index("rep")
    xs, ys, labs = [0.], [base.S5_lt15.mean()], ["No\ntarget"]
    for t in (.75, .80, .85, .90):
        s = d[d.case == f"target {t:.2f}"].set_index("rep")
        xs.append((s.obj - base.obj).mean()); ys.append(s.S5_lt15.mean()); labs.append(f"{100 * t:.0f}%")
    b.plot(xs, ys, "-o", color=BLUE, ms=5, lw=1.3)
    for x, y, l in zip(xs, ys, labs):
        b.annotate(l, (x, y), xytext=(6, 4), textcoords="offset points", fontsize=8)
    b.set_xlim(-.4, max(xs) * 1.18); b.set_ylim(0, max(ys) * 1.2)
    b.set_xlabel("Extra expected cost (EUR billion)"); b.set_ylabel("Chance of ending March 2028\nbelow 15% full (%)")
    letter(b, "b")
    fig.tight_layout(w_pad=1.4)
    fig.savefig(FIG / "fig3_refill.pdf"); fig.savefig(FIG / "fig3_refill.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    I = gm.Inputs()
    figure1(I); figure2(I); figure3()
