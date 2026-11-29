"""Run the fpsr prototype for Auckland, Christchurch and Wellington (NSHM 2022).

Outputs (in ./outputs):
  results.csv              annual rates, 50-yr probabilities, design-event probabilities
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
BUILDINGS = {  # name: (T1 [s], storeys, IMT used)
    "5-storey (T1=0.5 s)": (0.5, 5, "SA(0.5)"),
    "10-storey (T1=1.0 s)": (1.0, 10, "SA(1.0)"),
}

# Fragility parameters --------------------------------------------------------
TANK_MED, TANK_BETA = fpsr.HAZUS_TANK_UNANCHORED_STEEL["extensive"]
PFP_MED, PFP_BETA, _ = fpsr.fit_pfp_fragility(threshold_ratio=0.6, beta_fixed=0.4)
BETA_DEMAND = 0.4

rows = []
for city in CITIES:
    haz = fpsr.load_hazard(os.path.join(DATA, f"hazard-curves_{city}.csv"))
    for vs in VS30S:
        im, apoe = fpsr.get_curve(haz, vs, "PGA")
        tank = lambda x: fpsr.lognormal_cdf(x, TANK_MED, TANK_BETA)
        r_tank = fpsr.annual_rate(im, apoe, tank)
        pga_dbe = fpsr.im_at_poe(im, apoe)
        for bname, (T1, N, imt) in BUILDINGS.items():
            im_s, apoe_s = fpsr.get_curve(haz, vs, imt)
            pfp = lambda x: fpsr.pfp_fragility_on_sa(x, T1, N, PFP_MED, PFP_BETA, BETA_DEMAND)[0]
            r_pfp = fpsr.annual_rate(im_s, apoe_s, pfp)
            sa_dbe = fpsr.im_at_poe(im_s, apoe_s)
            p_tank_dbe = float(tank(pga_dbe))
            p_pfp_dbe = float(pfp(sa_dbe))
            rows.append({
                "city": city, "vs30": vs, "building": bname,
                "PGA_10in50_g": round(pga_dbe, 3), f"SA_T1_10in50_g": round(sa_dbe, 3),
                "drift_10in50_pct": round(100 * fpsr.sa_to_drift(sa_dbe, T1, N), 2),
                "tank_rate": r_tank, "tank_P50": fpsr.prob_in_years(r_tank),
                "pfp_rate": r_pfp, "pfp_P50": fpsr.prob_in_years(r_pfp),
                "tank_P_given_DBE": p_tank_dbe, "pfp_P_given_DBE": p_pfp_dbe,
                # both impaired in the same design-level event (capacities assumed independent)
                "both_P_given_DBE": p_tank_dbe * p_pfp_dbe,
            })

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "results.csv"), index=False)
pd.set_option("display.width", 200)
print(f"PFP fragility (SR304 fit): median drift = {100*PFP_MED:.2f} %, beta = {PFP_BETA}")
print(res.round(4).to_string(index=False))

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
colors = {400: "#4C72B0", 250: "#DD8452"}
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

# (a) fragility functions
ax = axes[0]
x = np.linspace(0.001, 2.0, 400)
ax.plot(x, fpsr.lognormal_cdf(x, TANK_MED, TANK_BETA), "k-", lw=2,
        label="Sprinkler water tank, loss of contents\n(HAZUS, unanchored steel; PGA)")
for bname, (T1, N, imt) in BUILDINGS.items():
    p, sa_med, bt = fpsr.pfp_fragility_on_sa(x, T1, N, PFP_MED, PFP_BETA, BETA_DEMAND)
    ax.plot(x, p, "--" if T1 == 0.5 else ":", lw=2,
            label=f"Fire-rated wall, integrity < 60 %\n{bname}; {imt}")
ax.set_xlabel("Intensity measure (g)")
ax.set_ylabel("P(impaired | IM)")
ax.set_title("(a) Fragility functions")
ax.legend(fontsize=7.5, loc="lower right")
ax.grid(alpha=0.3)

# (b) probability of impairment in 50 years
ax = axes[1]
b5 = res[res.building.str.startswith("5")]
xi = np.arange(len(CITIES))
w = 0.2
for j, vs in enumerate(VS30S):
    d = b5[b5.vs30 == vs].set_index("city").loc[CITIES]
    ax.bar(xi + (j - 0.5) * w * 2 - w / 2, 100 * d.tank_P50, w, color=colors[vs], alpha=0.55,
           hatch="//", edgecolor="k", label=f"Tank, Vs30={vs}")
    ax.bar(xi + (j - 0.5) * w * 2 + w / 2, 100 * d.pfp_P50, w, color=colors[vs],
           edgecolor="k", label=f"Wall (5-storey), Vs30={vs}")
ax.set_xticks(xi)
ax.set_xticklabels(CITIES)
ax.set_ylabel("Probability in 50 years (%)")
ax.set_title("(b) Impairment probability in 50 years")
ax.legend(fontsize=7.5)
ax.grid(axis="y", alpha=0.3)

# (c) conditional on design-level shaking (10 % in 50 yr)
ax = axes[2]
for j, vs in enumerate(VS30S):
    d = b5[b5.vs30 == vs].set_index("city").loc[CITIES]
    ax.plot(xi, 100 * d.tank_P_given_DBE, "o-", color=colors[vs], label=f"Tank, Vs30={vs}")
    ax.plot(xi, 100 * d.pfp_P_given_DBE, "s--", color=colors[vs], label=f"Wall (5-storey), Vs30={vs}")
    ax.plot(xi, 100 * d.both_P_given_DBE, "^:", color=colors[vs], label=f"Both, Vs30={vs}")
ax.set_xticks(xi)
ax.set_xticklabels(CITIES)
ax.set_ylabel("P(impaired | design-level shaking) (%)")
ax.set_title("(c) Given 10 %-in-50-yr shaking")
ax.legend(fontsize=7.5)
ax.grid(alpha=0.3)

fig.suptitle("Seismic impairment of fire protection: illustrative prototype (NSHM 2022 mean hazard)",
             fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "fig_fpsr_summary.png"), dpi=200)
print("saved", os.path.join(OUT, "fig_fpsr_summary.png"))
