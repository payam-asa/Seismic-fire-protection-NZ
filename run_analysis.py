"""Run the fpsr prototype (v0.2) for Auckland, Christchurch and Wellington (NSHM 2022).

New in v0.2
  * sprinkler piping as a third component (Soroushian et al. 2014, on PFA)
  * active system = water supply OR piping fails
  * dependence bounds: independent vs fully correlated components
  * epistemic uncertainty: NSHM 5 % and 95 % fractile hazard curves
  * one-at-a-time sensitivity of the key assumptions (tornado plot)

Outputs (in ./outputs):
  results.csv              all cities, sites, buildings and hazard fractiles
  sensitivity.csv          tornado data (Christchurch, Vs30 = 250, 5-storey)
  fig_fpsr_summary.png     key figure for the concept note
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import fpsr

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, OUT = os.path.join(HERE, "data", "nshm2022"), os.path.join(HERE, "outputs")
os.makedirs(OUT, exist_ok=True)

CITIES = ["Auckland", "Christchurch", "Wellington"]
VS30S = [400, 250]
STATS = ["mean", "0.05", "0.95"]
BUILDINGS = {  # name: (T1 [s], storeys, IMT used)
    "5-storey (T1=0.5 s)": (0.5, 5, "SA(0.5)"),
    "10-storey (T1=1.0 s)": (1.0, 10, "SA(1.0)"),
}

# Default parameters ------------------------------------------------------------
PFP_MED, PFP_BETA, _ = fpsr.fit_pfp_fragility(threshold_ratio=0.6, beta_fixed=0.4)
DEFAULTS = {
    "tank_med": fpsr.HAZUS_TANK_UNANCHORED_STEEL["extensive"][0],   # g PGA
    "tank_beta": fpsr.HAZUS_TANK_UNANCHORED_STEEL["extensive"][1],
    "pipe_med": fpsr.SOROUSHIAN_PIPING["case1"]["extensive"][0],    # g PFA
    "pipe_beta": fpsr.SOROUSHIAN_PIPING["case1"]["extensive"][1],
    "pfa_amp": 2.0,                                                 # PFA / PGA
    "wall_med": PFP_MED,                                            # drift ratio
    "wall_beta": PFP_BETA,
    "beta_demand": 0.4,
    "kappa": 1.5,                                                   # drift concentration
}


def evaluate(haz, vs, T1, N, imt, stat, P):
    """All results for one city / site / building / hazard statistic."""
    im, apoe = fpsr.get_curve(haz, vs, "PGA", stat)
    im_s, apoe_s = fpsr.get_curve(haz, vs, imt, stat)

    tank = lambda x: fpsr.lognormal_cdf(x, P["tank_med"], P["tank_beta"])
    pipe = lambda x: fpsr.piping_fragility_on_pga(x, P["pipe_med"], P["pipe_beta"],
                                                  P["pfa_amp"], P["beta_demand"])
    active = lambda x: fpsr.p_or(tank(x), pipe(x))   # same IM (PGA): integrate jointly
    wall = lambda x: fpsr.pfp_fragility_on_sa(x, T1, N, P["wall_med"], P["wall_beta"],
                                              P["beta_demand"], P["kappa"])[0]

    pga_dbe, sa_dbe = fpsr.im_at_poe(im, apoe), fpsr.im_at_poe(im_s, apoe_s)
    pt, pp, pw = float(tank(pga_dbe)), float(pipe(pga_dbe)), float(wall(sa_dbe))
    pa_ind, pa_cor = fpsr.p_or(pt, pp), fpsr.p_or(pt, pp, correlated=True)
    out = {
        "PGA_10in50_g": pga_dbe, "SA_T1_10in50_g": sa_dbe,
        "drift_10in50_pct": 100 * fpsr.sa_to_drift(sa_dbe, T1, N, kappa=P["kappa"]),
        "tank_P50": fpsr.prob_in_years(fpsr.annual_rate(im, apoe, tank)),
        "pipe_P50": fpsr.prob_in_years(fpsr.annual_rate(im, apoe, pipe)),
        "active_P50": fpsr.prob_in_years(fpsr.annual_rate(im, apoe, active)),
        "wall_P50": fpsr.prob_in_years(fpsr.annual_rate(im_s, apoe_s, wall)),
        "tank_P_DBE": pt, "pipe_P_DBE": pp,
        "active_P_DBE_indep": pa_ind, "active_P_DBE_corr": pa_cor,
        "wall_P_DBE": pw,
        "both_P_DBE_indep": fpsr.p_and(pa_ind, pw),
        "both_P_DBE_corr": fpsr.p_and(pa_cor, pw, correlated=True),
    }
    return out


# ---------------------------------------------------------------------------
# 1. Main results
# ---------------------------------------------------------------------------
HAZ = {c: fpsr.load_hazard(os.path.join(DATA, f"hazard-curves_{c}.csv")) for c in CITIES}
rows = []
for city in CITIES:
    for vs in VS30S:
        for bname, (T1, N, imt) in BUILDINGS.items():
            for stat in STATS:
                r = evaluate(HAZ[city], vs, T1, N, imt, stat, DEFAULTS)
                rows.append({"city": city, "vs30": vs, "building": bname, "hazard": stat, **r})
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "results.csv"), index=False)

pd.set_option("display.width", 220)
show = res[(res.hazard == "mean") & res.building.str.startswith("5")]
cols = ["city", "vs30", "tank_P50", "pipe_P50", "active_P50", "wall_P50",
        "active_P_DBE_indep", "wall_P_DBE", "both_P_DBE_indep", "both_P_DBE_corr"]
print(f"Wall fragility (SR304 fit): median drift = {100*PFP_MED:.2f} %, beta = {PFP_BETA}")
print((show[cols].set_index(["city", "vs30"]) * 100).round(1).to_string())

# ---------------------------------------------------------------------------
# 2. Sensitivity (one at a time), Christchurch, Vs30 = 250, 5-storey, mean hazard
# ---------------------------------------------------------------------------
SENS_CASE = ("Christchurch", 250, "5-storey (T1=0.5 s)")
METRIC = "both_P_DBE_indep"
T1, N, imt = BUILDINGS[SENS_CASE[2]]
base = evaluate(HAZ[SENS_CASE[0]], SENS_CASE[1], T1, N, imt, "mean", DEFAULTS)[METRIC]
variations = {
    "Wall median drift (±20%)": ("wall_med", 0.8, 1.2),
    "Wall dispersion (±20%)": ("wall_beta", 0.8, 1.2),
    "Drift concentration κ (±20%)": ("kappa", 0.8, 1.2),
    "Demand dispersion (±20%)": ("beta_demand", 0.8, 1.2),
    "Tank median PGA (±20%)": ("tank_med", 0.8, 1.2),
    "Piping median PFA (±20%)": ("pipe_med", 0.8, 1.2),
    "PFA amplification (1.5 to 3.0)": ("pfa_amp", 0.75, 1.5),
}
sens = []
for label, (key, lo, hi) in variations.items():
    vals = []
    for f in (lo, hi):
        P = dict(DEFAULTS, **{key: DEFAULTS[key] * f})
        vals.append(evaluate(HAZ[SENS_CASE[0]], SENS_CASE[1], T1, N, imt, "mean", P)[METRIC])
    sens.append({"parameter": label, "low": vals[0], "high": vals[1]})
# alternative piping system: weakest case in Soroushian et al.
P5 = dict(DEFAULTS, pipe_med=fpsr.SOROUSHIAN_PIPING["case5"]["extensive"][0],
          pipe_beta=fpsr.SOROUSHIAN_PIPING["case5"]["extensive"][1])
sens.append({"parameter": "Piping: weakest case (Case 5)", "low": base,
             "high": evaluate(HAZ[SENS_CASE[0]], SENS_CASE[1], T1, N, imt, "mean", P5)[METRIC]})
# hazard fractiles
fr = [evaluate(HAZ[SENS_CASE[0]], SENS_CASE[1], T1, N, imt, s, DEFAULTS)[METRIC] for s in ("0.05", "0.95")]
sens.append({"parameter": "NSHM hazard (5% to 95% fractile)", "low": fr[0], "high": fr[1]})
sens = pd.DataFrame(sens)
sens["swing"] = (sens.high - sens.low).abs()
sens = sens.sort_values("swing")
sens.to_csv(os.path.join(OUT, "sensitivity.csv"), index=False)
print(f"\nSensitivity of P(both impaired | DBE), {SENS_CASE}: base = {100*base:.1f} %")
print((sens.set_index("parameter")[["low", "high"]] * 100).round(1).to_string())

# ---------------------------------------------------------------------------
# 3. Figure
# ---------------------------------------------------------------------------
C400, C250 = "#4C72B0", "#DD8452"
colors = {400: C400, 250: C250}
fig, axes = plt.subplots(2, 2, figsize=(13, 9.2))

# (a) fragility functions
ax = axes[0, 0]
x = np.linspace(0.001, 2.0, 400)
ax.plot(x, fpsr.lognormal_cdf(x, DEFAULTS["tank_med"], DEFAULTS["tank_beta"]), "k-", lw=2,
        label="Water tank, loss of contents (HAZUS; PGA)")
for case, ls in (("case1", "-"), ("case5", "-.")):
    m, b = fpsr.SOROUSHIAN_PIPING[case]["extensive"]
    ax.plot(x, fpsr.piping_fragility_on_pga(x, m, b, DEFAULTS["pfa_amp"], DEFAULTS["beta_demand"]),
            ls, color="#55A868", lw=2,
            label=f"Sprinkler piping leakage, {'benchmark' if case == 'case1' else 'weakest'} "
                  f"(Soroushian; PGA, PFA = 2×PGA)")
for bname, (T1_, N_, imt_) in BUILDINGS.items():
    p = fpsr.pfp_fragility_on_sa(x, T1_, N_, PFP_MED, PFP_BETA, DEFAULTS["beta_demand"])[0]
    ax.plot(x, p, "--" if T1_ == 0.5 else ":", color="#C44E52", lw=2,
            label=f"Fire-rated wall, integrity < 60%, {bname.split(' (')[0]}; {imt_}")
ax.set_xlabel("Intensity measure (g)")
ax.set_ylabel("P(impaired | IM)")
ax.set_title("(a) Fragility functions")
ax.legend(fontsize=7.2, loc="lower right")
ax.grid(alpha=0.3)

# (b) 50-year probabilities with 5-95 % hazard fractiles, 5-storey
ax = axes[0, 1]
b5 = res[res.building.str.startswith("5")]
xi = np.arange(len(CITIES))
w = 0.18
offsets = {("active", 400): -1.5, ("wall", 400): -0.5, ("active", 250): 0.5, ("wall", 250): 1.5}
for (comp, vs), off in offsets.items():
    m = b5[(b5.vs30 == vs) & (b5.hazard == "mean")].set_index("city").loc[CITIES][f"{comp}_P50"] * 100
    lo = b5[(b5.vs30 == vs) & (b5.hazard == "0.05")].set_index("city").loc[CITIES][f"{comp}_P50"] * 100
    hi = b5[(b5.vs30 == vs) & (b5.hazard == "0.95")].set_index("city").loc[CITIES][f"{comp}_P50"] * 100
    ax.bar(xi + off * w, m, w, color=colors[vs], alpha=0.55 if comp == "active" else 1.0,
           hatch="//" if comp == "active" else None, edgecolor="k",
           yerr=[m - lo, hi - m], capsize=3,
           label=f"{'Active (tank or piping)' if comp == 'active' else 'Fire-rated wall'}, Vs30={vs}")
ax.set_xticks(xi)
ax.set_xticklabels(CITIES)
ax.set_ylabel("Probability in 50 years (%)")
ax.set_title("(b) Impairment in 50 years, 5-storey\n(bars: mean hazard; whiskers: 5–95% fractiles)")
ax.legend(fontsize=7.5)
ax.grid(axis="y", alpha=0.3)

# (c) both impaired given design-level shaking: independent vs correlated
ax = axes[1, 0]
for vs in VS30S:
    d = b5[(b5.vs30 == vs) & (b5.hazard == "mean")].set_index("city").loc[CITIES]
    ax.fill_between(xi, 100 * d.both_P_DBE_indep, 100 * d.both_P_DBE_corr, color=colors[vs], alpha=0.25)
    ax.plot(xi, 100 * d.both_P_DBE_indep, "^-", color=colors[vs], label=f"Independent, Vs30={vs}")
    ax.plot(xi, 100 * d.both_P_DBE_corr, "v--", color=colors[vs], label=f"Fully correlated, Vs30={vs}")
ax.set_xticks(xi)
ax.set_xticklabels(CITIES)
ax.set_ylabel("P(active AND passive impaired | DBE) (%)")
ax.set_title("(c) Both systems impaired, given 10%-in-50-yr shaking, 5-storey")
ax.legend(fontsize=7.5)
ax.grid(alpha=0.3)

# (d) tornado
ax = axes[1, 1]
yi = np.arange(len(sens))
ax.barh(yi, 100 * (sens.high - base), left=100 * base, color="#8172B2", alpha=0.8, label="High value")
ax.barh(yi, 100 * (sens.low - base), left=100 * base, color="#937860", alpha=0.8, label="Low value")
ax.axvline(100 * base, color="k", lw=1)
ax.set_yticks(yi)
ax.set_yticklabels(sens.parameter, fontsize=8)
ax.set_xlabel("P(both impaired | DBE) (%)")
ax.set_title(f"(d) Sensitivity: Christchurch, Vs30=250, 5-storey (base {100*base:.1f}%)")
ax.legend(fontsize=7.5, loc="lower right")
ax.grid(axis="x", alpha=0.3)

fig.suptitle("Seismic impairment of fire protection: illustrative prototype v0.2 (NSHM 2022)", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_fpsr_summary.png"), dpi=200)
print("saved", os.path.join(OUT, "fig_fpsr_summary.png"))
