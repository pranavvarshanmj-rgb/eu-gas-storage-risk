"""Winter without Yamal: replication code.

1. Weather-demand regression for EU27 gas use (Eurostat, 2015-2025).
2. Monte Carlo of EU storage on 31 March 2027, with and without the ban on Russian LNG.
3. Two-stage stochastic linear programme for the 2027 refill and winter 2027/28.

Run:  python gas_model.py            (writes results/*.csv and results/summary.json)
Needs: numpy, pandas, scipy, statsmodels.  All energy in TWh (gross calorific value).
"""
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import statsmodels.api as sm
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "results"
SEED = 20261227
REG = ["tight", "middle", "ample"]
QMAP = {1: 1, 2: 2, 3: 3, 4: 4, 5: 1}          # model quarter -> calendar quarter

# --------------------------------------------------------------------------- inputs from outside Eurostat
STOCK_25DEC, FILL_25DEC, FILL_1DEC = 620.41, 0.5479, 0.6393   # GIE AGSI, EU aggregate, gas days 25 and 1 Dec 2026
ECB = {2027: 67.8, 2028: 39.4}                  # ECB (2026), annual gas price assumptions, EUR/MWh
# quarterly path: straight line through the two annual averages, each placed at mid-year (keeps the 2027 mean at 67.8)
FWD = {q: ECB[2027] + (ECB[2028] - ECB[2027]) * (q - 2.5) / 4 for q in (1, 2, 3, 4, 5)}
CAL28 = ECB[2028]


def read(name):
    d = pd.read_csv(DATA / name, index_col=0)
    d.index = pd.PeriodIndex(d.index, freq="M")
    return d


def days(ix):
    return np.array([p.days_in_month for p in ix])


# --------------------------------------------------------------------------- 1. demand
class Inputs:
    def __init__(self, detrend=True):
        T = 1 / 3600
        self.C = read("eurostat_nrg_cb_gasm_consumption_eu27_tj.csv").iloc[:, 0] * T
        self.H = read("eurostat_nrg_chdd_m_eu27.csv").iloc[:, 0]
        self.imp = read("eurostat_nrg_ti_gasm_eu27_tj.csv") * T
        self.bal = read("eurostat_nrg_cb_gasm_balance_eu27_tj.csv") * T
        crisis = (pd.Period("2021-07", "M"), pd.Period("2022-12", "M"))
        self.sample = pd.PeriodIndex([p for p in pd.period_range("2015-01", "2025-12", freq="M")
                                      if not crisis[0] <= p <= crisis[1]])
        self.fit = sm.OLS(self.C.loc[self.sample].values / days(self.sample), self.design(self.sample)).fit(
            cov_type="HAC", cov_kwds={"maxlags": 3})
        b, V = self.fit.params, self.fit.cov_params()
        self.beta_pre, self.beta = b["h"], b["h"] + b["post_h"]
        self.beta_se = np.sqrt(V.loc["h", "h"] + V.loc["post_h", "post_h"] + 2 * V.loc["h", "post_h"])
        self.a = {q: sum((b[f"m{m}"] + b["post"]) * pd.Period(f"2027-{m:02d}", "M").days_in_month
                         for m in range(3 * q - 2, 3 * q + 1)) for q in (1, 2, 3, 4)}
        # quarterly degree days: linear trend, level taken at 2027, residuals are the weather sample
        hq = self.H.groupby([self.H.index.year, self.H.index.quarter]).sum().unstack()
        self.hq, self.lev, self.res, self.trend = hq, {}, {}, {}
        for q in (1, 2, 3, 4):
            y = hq[q]
            f = sm.OLS(y.values, sm.add_constant(y.index.values - 2027)).fit()
            if detrend:
                self.lev[q], self.res[q] = f.params[0], pd.Series(f.resid, index=y.index)
            else:
                self.lev[q], self.res[q] = y.mean(), y - y.mean()
            self.trend[q] = (f.params[1], f.pvalues[1])
        self.pairs = np.array([(self.res[4][y], self.res[1][y + 1]) for y in range(1985, 2025)])
        self.loyo = self.leave_one_year_out()
        w = self.loyo[self.loyo["quarter"].isin([1, 4])]
        self.sig_d = float(np.sqrt((w["error"] ** 2).mean()))
        # supply side
        im, ba = self.imp, self.bal.fillna(0)
        ix = pd.period_range("2025-01", "2026-09", freq="M")
        pipe_ru = im.russia_all - im.russia_lng
        # October 2025 carries no Russian pipeline gas in the file, a reporting gap: use its neighbours' mean
        gap = pd.Period("2025-10", "M")
        pipe_ru[gap] = (pipe_ru[gap - 1] + pipe_ru[gap + 1]) / 2
        other = self.C.loc[ix] + ba.stock_change.loc[ix] - im.lng_total.loc[ix] - pipe_ru.loc[ix]
        Q = lambda s: s.groupby(pd.PeriodIndex(s.index, freq="Q")).sum()
        o, l = Q(other), Q(im.lng_total.loc[ix])
        self.N = {1: (o["2025Q1"] + o["2026Q1"]) / 2, 2: (o["2025Q2"] + o["2026Q2"]) / 2,
                  3: (o["2025Q3"] + o["2026Q3"]) / 2, 4: o["2025Q4"]}
        self.sig_n = 20.0
        self.RP = pipe_ru.loc["2025-11":"2026-10"].sum() / 4
        # Russian LNG: 2024, the last year in Eurostat's annual file
        yr = pd.read_csv(DATA / "eurostat_nrg_ti_gas_annual_eu27_tj.csv", index_col="year")
        self.RL = yr.loc[2024, "russia_lng"] * T / 4
        # the same from the monthly file, last twelve months before the drop in July 2026 (sensitivity test)
        self.RL_monthly = im.russia_lng.loc["2025-07":"2026-06"].sum() / 4
        # injection limit: the fastest quarterly fill on record, summer 2022
        fill = read("eurostat_nrg_cb_gasm_stock_change_2022_tj.csv").iloc[:, 0] * T
        self.inj = max(fill.loc["2022-04":"2022-06"].sum(), fill.loc["2022-07":"2022-09"].sum())
        self.LQ1 = l["2026Q1"]
        self.A = {2: l["2025Q2"], 3: l["2025Q3"], 4: l["2025Q4"], 5: l["2026Q1"]}
        r = (l["2026Q2"] + l["2026Q3"]) / (l["2025Q2"] + l["2025Q3"])
        self.ratio_summer = r
        self.mult = {"tight": {1: .90, 2: r, 3: r, 4: .90, 5: .90},
                     "middle": {1: 1.05, 2: (r + 1.10) / 2, 3: (r + 1.10) / 2, 4: 1.05, 5: 1.05},
                     "ample": {1: 1.20, 2: 1.10, 3: 1.10, 4: 1.20, 5: 1.20}}
        self.WGV = STOCK_25DEC / FILL_25DEC
        self.S0 = STOCK_25DEC - 6 * (FILL_1DEC * self.WGV - STOCK_25DEC) / 24

    def design(self, ix):
        h = self.H.loc[ix].values / days(ix)
        post = (ix >= pd.Period("2022-09", "M")).astype(float)
        X = pd.DataFrame({"h": h, "post": post, "post_h": post * h}, index=ix)
        for k in range(1, 13):
            X[f"m{k}"] = (ix.month == k).astype(float)
        return X

    def leave_one_year_out(self):
        rows = []
        for yr in (2023, 2024, 2025):
            tr = self.sample[self.sample.year != yr]
            te = pd.period_range(f"{yr}-01", f"{yr}-12", freq="M")
            b = sm.OLS(self.C.loc[tr].values / days(tr), self.design(tr)).fit()
            d = pd.DataFrame({"pred": b.predict(self.design(te)).values * days(te), "actual": self.C.loc[te].values},
                             index=te)
            d = d.groupby(te.quarter).sum()
            for q, r in d.iterrows():
                rows.append(dict(year=yr, quarter=q, pred=r.pred, actual=r.actual, error=r.pred - r.actual))
        return pd.DataFrame(rows)

    def demand(self, q, h=0.0, delta=0.05):
        return (1 - delta) * (self.a[q] + self.beta * (self.lev[q] + h))


# --------------------------------------------------------------------------- 2. end-of-winter Monte Carlo
def end_march(I, lost, delta=0.05, n=200_000, sig_d=None, regimes=REG, seed=SEED, floor=0.):
    g = np.random.default_rng(seed)
    w = g.choice(I.res[1].values, n)
    e = g.normal(0, I.sig_d if sig_d is None else sig_d, n)
    v = g.normal(0, I.sig_n, n)
    r = g.integers(0, len(regimes), n)
    A = np.array([I.mult[k][1] * I.LQ1 for k in regimes])[r]
    S = I.S0 + I.N[1] + I.RP + A - lost - I.demand(1, w, delta) + e + v
    return 100 * np.maximum(S, floor) / I.WGV, r


def stats(p):
    return dict(mean=p.mean(), p5=np.percentile(p, 5), median=np.median(p), p95=np.percentile(p, 95),
                lt30=100 * (p < 30).mean(), lt20=100 * (p < 20).mean(), lt10=100 * (p < 10).mean())


# --------------------------------------------------------------------------- 3. stochastic programme
XB = np.r_[np.round(np.arange(-.30, .301, .05), 2), .45]        # LNG purchase steps, share of A
SB = np.array([0, .02, .04, .06, .08, .10])                     # extra savings steps, share of demand
TB = np.array([.10, .15, .20, .25, .30, .35, .40, .50, .60, 1.0])   # terminal stock steps
MISS = 200.0                                                    # EUR/MWh, signal for missing a filling target
PAR = dict(eps=0.5, eta=0.10, voll=500., loss_w=.5, loss_s=.10, lng_ban=(1, 2, 3, 4, 5), pipe_ban=(4, 5),
           smin=.10, theta=None, delta=.05, cal28=CAL28, sref=.30, kappa=1.0)


def scenario_draws(I, seed, nper=41, nl=30):
    """nper April nodes per LNG regime; nl winter-2027/28 leaves per node."""
    g = np.random.default_rng(seed)
    nodes, leaves = [], []
    for r in REG:
        k = g.permutation(I.res[1].values)[:nper]
        nodes += [(r, k[i], g.normal(0, I.sig_d), g.normal(0, I.sig_n)) for i in range(nper)]
    for _ in nodes:
        z = g.normal(size=(nl, 4)) * [I.sig_d, I.sig_d, I.sig_n, I.sig_n]
        leaves.append(np.c_[I.pairs[g.permutation(40)[:nl]], z])
    return nodes, leaves


def solve(I, par, nodes, leaves, fix_s3=None):
    p = {**PAR, **par}
    W, eps, dl, voll = I.WGV, p["eps"], p["delta"], p["voll"]
    c, lb, ub, R, K, V, lo, hi = [], [], [], [], [], [], [], []

    def var(cost, l, u):
        c.append(cost); lb.append(l); ub.append(u)
        return len(c) - 1

    def row(terms, a, b):
        k = len(lo)
        for j, v in terms:
            R.append(k); K.append(j); V.append(v)
        lo.append(a); hi.append(b)

    lost = lambda t: (I.RL * (p["loss_w"] if t in (1, 4, 5) else p["loss_s"])) if t in p["lng_ban"] else 0.
    pipe = lambda t: 0. if t in p["pipe_ban"] else I.RP
    price0 = {t: p["kappa"] * FWD[t] for t in FWD}
    Dbar = {t: I.demand(QMAP[t], 0., dl) for t in QMAP}

    def quarter(t, r, pr, prev, rhs, cost):
        """balance for one quarter; returns the closing stock and the decision blocks"""
        A = I.A[t] * I.mult[r][t]
        x = []
        for a, b in zip(XB[:-1], XB[1:]):
            u = price0[t] * (1 + (a + b) / 2 / eps)
            x.append(var(pr * u, 0, (b - a) * A)); cost.append((x[-1], u))
        s = []
        for a, b in zip(SB[:-1], SB[1:]):
            u = FWD[t] * (1 + (a + b) / 2 / p["eta"])
            s.append(var(pr * u, 0, (b - a) * Dbar[t])); cost.append((s[-1], u))
        short = var(pr * voll, 0, None); cost.append((short, voll))
        spill = var(0, 0, None)
        S = var(0, p["smin"] * W, W)
        b = rhs + A * (1 + XB[0]) - lost(t) + pipe(t)
        row([(S, 1), (prev, -1), (short, -1), (spill, 1)] + [(v, -1) for v in x + s], b, b)
        return S, (t, A, x), s, short

    pn = 1 / len(nodes)
    N, L, missed = [], [], []
    for n, (r, w1, e1, g1) in enumerate(nodes):
        cost = []
        b1 = I.S0 + I.N[1] + g1 + pipe(1) + I.mult[r][1] * I.LQ1 - lost(1) - I.demand(1, w1, dl) - e1
        s1 = min(max(b1, p["smin"] * W), W)            # stock on 1 April is an outcome, not a choice
        S1, u1 = var(0, s1, s1), max(0., p["smin"] * W - b1)
        prev, blocks, sav = S1, [], []
        for t in (2, 3):
            S, bl, s, _ = quarter(t, r, pn, prev, I.N[t] - Dbar[t], cost)
            row([(S, 1), (prev, -1)], -np.inf, I.inj)
            blocks.append(bl); sav.append(s); prev = S
        if p["theta"]:
            m = var(pn * MISS, 0, None); missed.append(m); row([(prev, 1), (m, 1)], p["theta"] * W, np.inf)
        if fix_s3 is not None:
            a = var(pn * voll, 0, None); b = var(pn * voll, 0, None); cost += [(a, voll), (b, voll)]
            row([(prev, 1), (a, 1), (b, -1)], fix_s3[n], fix_s3[n])
        N.append((S1, prev, blocks, sav, u1, r, cost))
        pl = pn / len(leaves[n])
        for h4, h5, e4, e5, g4, g5 in leaves[n]:
            lc = []
            S4, b4, s4, o4 = quarter(4, r, pl, prev, I.N[4] + g4 - I.demand(4, h4, dl) - e4, lc)
            S5, b5, s5, o5 = quarter(5, r, pl, S4, I.N[1] + g5 - I.demand(1, h5, dl) - e5, lc)
            tv = []
            for a, b in zip(TB[:-1], TB[1:]):        # stock left over is worth what it would cost to replace
                u = p["cal28"] * max(.05, 1 + (p["sref"] - (a + b) / 2) * W / (eps * (I.A[2] + I.A[3])))
                tv.append(var(-pl * u, 0, (b - a) * W)); lc.append((tv[-1], -u))
            row([(S5, 1)] + [(v, -1) for v in tv], TB[0] * W, TB[0] * W)
            L.append((n, S5, (b4, b5), (s4, s5), (o4, o5), lc))
    M = sp.csr_matrix((V, (R, K)), shape=(len(lo), len(c)))
    lo, hi = np.array(lo), np.array(hi)
    eq = lo == hi
    le, ge = ~eq & np.isfinite(hi), ~eq & np.isfinite(lo)
    G = sp.vstack([M[le], -M[ge]]); h = np.r_[hi[le], -lo[ge]]
    sol = linprog(c, A_ub=G, b_ub=h, A_eq=M[eq], b_eq=hi[eq], bounds=np.c_[lb, ub], method="highs")
    if sol.status != 0:
        raise RuntimeError(sol.message)
    x = sol.x
    tot = lambda v: float(x[v].sum())
    price = lambda b: price0[b[0]] * (1 + (XB[0] + tot(b[2]) / b[1]) / eps)
    lng = lambda b: b[1] * (1 + XB[0]) + tot(b[2]) - lost(b[0])
    reg = np.array([n[5] for n in N])
    return dict(
        obj=(sol.fun - MISS * pn * x[missed].sum()) / 1e3, nvar=len(c), nrow=len(lo), reg=reg, lreg=reg[[l[0] for l in L]],
        S1=x[[n[0] for n in N]], S3=x[[n[1] for n in N]], S5=x[[l[1] for l in L]],
        short=np.array([x[list(l[4])].sum() for l in L]), short1=np.array([n[4] for n in N]),
        pS=np.array([[price(b) for b in n[2]] for n in N]), pW=np.array([[price(b) for b in l[2]] for l in L]),
        lngS=np.array([sum(lng(b) for b in n[2]) for n in N]), lngW=np.array([sum(lng(b) for b in l[2]) for l in L]),
        savS=np.array([sum(tot(s) for s in n[3]) for n in N]), savW=np.array([sum(tot(s) for s in l[3]) for l in L]))


def calibrate(I, par, nodes, leaves):
    """scale the LNG price intercept so the mean price Apr 2027-Mar 2028 equals the mean of the ECB path"""
    k, target = 1.0, np.mean([FWD[t] for t in (2, 3, 4, 5)])
    for _ in range(14):
        o = solve(I, {**par, "kappa": k}, nodes, leaves)
        m = (o["pS"].mean() + o["pW"].mean()) / 2
        if abs(m / target - 1) < .002:
            break
        k *= target / m
    return k


def digest(I, o):
    pc = lambda v: 100 * v / I.WGV
    d = dict(obj=o["obj"], S1=pc(o["S1"].mean()), S3=pc(o["S3"].mean()), S5=pc(o["S5"].mean()),
             S5_lt15=100 * (o["S5"] < .15 * I.WGV).mean(), S5_lt30=100 * (o["S5"] < .30 * I.WGV).mean(),
             price_summer=o["pS"].mean(), price_winter=o["pW"].mean(),
             price=(o["pS"].mean() + o["pW"].mean()) / 2, price_w95=np.percentile(o["pW"].mean(1), 95),
             lng=o["lngS"].mean() + o["lngW"].mean(), saving=o["savS"].mean() + o["savW"].mean(),
             short=o["short"].mean(), short_q1=o["short1"].mean())
    for r in REG:
        d[f"S3_{r}"] = pc(o["S3"][o["reg"] == r].mean())
        d[f"price_{r}"] = (o["pS"][o["reg"] == r].mean() + o["pW"][o["lreg"] == r].mean()) / 2
    return d


NOBAN = dict(lng_ban=(), pipe_ban=())
POLICY = {"legislated": {}, "no phase-out": NOBAN, "LNG ban only": dict(pipe_ban=()),
          "LNG ban from April 2027": dict(lng_ban=(2, 3, 4, 5)),
          "legislated, Yamal stranded": dict(loss_w=1., loss_s=1.)}
TARGETS = (.75, .80, .85, .90)


def one_replication(args):
    seed, kappa = args
    I = Inputs()
    nodes, leaves = scenario_draws(I, seed)
    rows = []
    base = solve(I, dict(kappa=kappa), nodes, leaves)
    for nm, par in POLICY.items():
        o = base if nm == "legislated" else solve(I, {**par, "kappa": kappa}, nodes, leaves)
        rows.append(dict(rep=seed, case=nm, **digest(I, o)))
    for th in TARGETS:
        rows.append(dict(rep=seed, case=f"target {th:.2f}", **digest(I, solve(I, dict(kappa=kappa, theta=th), nodes, leaves))))
    # value of the stochastic solution: plan for the average winter, then face all winters
    mean_leaf = [np.zeros((1, 6)) for _ in nodes]
    ev = solve(I, dict(kappa=kappa), nodes, mean_leaf)
    rows.append(dict(rep=seed, case="average-winter plan", **digest(I, solve(I, dict(kappa=kappa), nodes, leaves, fix_s3=ev["S3"]))))
    pol = pd.DataFrame(dict(rep=seed, regime=base["reg"], S1=100 * base["S1"] / I.WGV, S3=100 * base["S3"] / I.WGV))
    return rows, pol


def one_sensitivity(args):
    nm, par = args
    I = Inputs()
    nodes, leaves = scenario_draws(I, 1, nl=20)
    k = calibrate(I, par, nodes, leaves)
    a = digest(I, solve(I, {**par, "kappa": k}, nodes, leaves))
    b = digest(I, solve(I, {**par, **NOBAN, "kappa": k}, nodes, leaves))
    t75, t90 = (digest(I, solve(I, {**par, "theta": th, "kappa": k}, nodes, leaves)) for th in (.75, .90))
    return dict(case=nm, kappa=k, S3=a["S3"], S3_noban=b["S3"], price_effect=a["price"] - b["price"],
                S5_lt15=a["S5_lt15"], S5_lt15_noban=b["S5_lt15"], cost75=t75["obj"] - a["obj"],
                cost90=t90["obj"] - a["obj"], S5_lt15_t75=t75["S5_lt15"], S5_lt15_t90=t90["S5_lt15"])


def main():
    t0 = time.time()
    OUT.mkdir(exist_ok=True)
    I = Inputs()
    f = I.fit
    S = dict(n=int(f.nobs), r2=f.rsquared, beta_pre=I.beta_pre, beta_pre_se=f.bse["h"], beta=I.beta, beta_se=I.beta_se,
             post=f.params["post"], post_p=f.pvalues["post"], post_h_p=f.pvalues["post_h"], sig_d=I.sig_d,
             loyo_mape=float(100 * (I.loyo.error.abs() / I.loyo.actual).mean()), a=I.a, hdd_level=I.lev,
             hdd_trend_q1=I.trend[1], hdd_sd_q1=float(I.res[1].std(ddof=0)), N=I.N, RP=I.RP, RL=I.RL, RL_monthly=I.RL_monthly, inj=I.inj, price_path=FWD, LQ1=I.LQ1, A=I.A,
             summer_ratio=I.ratio_summer, WGV=I.WGV, S0=I.S0, S0_pct=100 * I.S0 / I.WGV,
             demand_q1=I.demand(1), saving_half=100 * .5 * I.RL / I.demand(1), saving_none=100 * I.RL / I.demand(1),
             weather_sd=.95 * I.beta * float(I.res[1].std(ddof=0)))
    # check on the first quarter of 2026 (no degree-day data yet, so against the full predictive distribution)
    g = np.random.default_rng(SEED)
    d26 = I.demand(1, g.choice(I.res[1].values, 200_000), 0.) + g.normal(0, I.sig_d, 200_000)
    act = I.C.loc["2026-01":"2026-03"].sum()
    S["q1_2026"] = dict(actual=act, mean=d26.mean(), percentile=100 * (d26 < act).mean())
    q3 = lambda y: I.C.loc[f"{y}-07":f"{y}-09"].sum()
    S["q3_2026_vs_2023_25"] = 100 * (q3(2026) / np.mean([q3(y) for y in (2023, 2024, 2025)]) - 1)
    I.loyo.to_csv(OUT / "demand_leave_one_year_out.csv", index=False)
    pd.DataFrame(dict(estimate=f.params, std_error=f.bse)).to_csv(OUT / "demand_coefficients.csv", index_label="term")

    rows = []
    for nm, share in (("no ban", 0.), ("ban, half recovered", .5), ("ban, none recovered", 1.)):
        p, r = end_march(I, share * I.RL)
        rows.append(dict(case=nm, regime="all", **stats(p)))
        rows += [dict(case=nm, regime=k, **stats(p[r == i])) for i, k in enumerate(REG)]
    pd.DataFrame(rows).to_csv(OUT / "end_march_2027.csv", index=False)
    J = Inputs(detrend=False)
    sens = []
    for nm, I_, kw in (("central", I, {}), ("no price response of demand", I, dict(delta=0.)),
                       ("price response of 10%", I, dict(delta=.10)), ("degree days not detrended", J, {}),
                       ("demand error halved", I, dict(sig_d=I.sig_d / 2)), ("Russian LNG from monthly file", I, dict(rl=I.RL_monthly))):
        rl = kw.pop("rl", I.RL)
        a, b = stats(end_march(I_, .5 * rl, **kw)[0]), stats(end_march(I_, 0., **kw)[0])
        sens.append(dict(case=nm, median=a["median"], lt20=a["lt20"], lt20_noban=b["lt20"], shift=a["lt20"] - b["lt20"]))
    pd.DataFrame(sens).to_csv(OUT / "end_march_sensitivity.csv", index=False)

    nodes, leaves = scenario_draws(I, 1, nl=20)
    kappa = calibrate(I, {}, nodes, leaves)
    S["kappa"] = kappa
    o = solve(I, dict(kappa=kappa), *scenario_draws(I, 101))
    S["lp_size"] = (o["nvar"], o["nrow"])
    S["max_lng_quarter"] = float(max(o["lngS"].max(), o["lngW"].max()) / 2)
    print("setup done", round(time.time() - t0), "s", flush=True)
    with Pool(2) as pool:
        out = pool.map(one_replication, [(100 + i, kappa) for i in range(1, 11)])
        runs = pd.DataFrame([r for a, _ in out for r in a])
        runs.to_csv(OUT / "programme_replications.csv", index=False)
        pd.concat([b for _, b in out]).to_csv(OUT / "programme_policy.csv", index=False)
        print("replications done", round(time.time() - t0), "s", flush=True)
        grid = [("central", {}), ("supply elasticity 0.2", dict(eps=.2)), ("supply elasticity 1.0", dict(eps=1.)),
                ("shortage cost 1,000", dict(voll=1000.)), ("no recovery of Yamal LNG", dict(loss_w=1., loss_s=1.)),
                ("2028 gas at 55", dict(cal28=55.)), ("saving elasticity 0.05", dict(eta=.05)),
                ("saving elasticity 0.20", dict(eta=.20))]
        pd.DataFrame(pool.map(one_sensitivity, grid)).to_csv(OUT / "programme_sensitivity.csv", index=False)
    json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)
    print("all done", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    sys.exit(main())
