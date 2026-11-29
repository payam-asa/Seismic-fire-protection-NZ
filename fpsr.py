"""
fpsr: Fire Protection Seismic Reliability (prototype)

Combines NZ NSHM 2022 hazard curves with seismic fragility functions to estimate
the annual probability that a building's fire protection is impaired by
earthquake shaking:

  * sprinkler water supply  -> on-ground steel tank, HAZUS fragility (PGA)
  * sprinkler piping        -> system fragility on peak floor acceleration
                               (Soroushian et al. 2014), PFA from PGA
  * passive fire protection -> plasterboard fire-rated walls, fragility on
                               inter-storey drift fitted to BRANZ SR304 tests

Chain (PBEE): hazard lambda(IM) -> EDP (drift) -> damage state -> annual rate.

This is an illustrative prototype for a PhD concept note. All assumptions are
stated in the code and README; results are indicative only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

G = 9.81  # m/s2


# --------------------------------------------------------------------------
# 1. Hazard curves (NSHM 2022 web-app CSV export)
# --------------------------------------------------------------------------
def load_hazard(path: str) -> pd.DataFrame:
    """Read an NSHM 'hazard-curves' CSV into long format.

    Returns columns: vs30, imt, statistic, im (g), apoe (annual prob. of exceedance)
    """
    df = pd.read_csv(path, skiprows=1)
    im_cols = [c for c in df.columns if c.startswith("annual poe")]
    ims = np.array([float(c.split("-")[1].strip().rstrip("g")) for c in im_cols])
    rows = []
    for _, r in df.iterrows():
        rows.append(pd.DataFrame({
            "vs30": int(r["vs30"]), "imt": r["period"], "statistic": str(r["statistic"]),
            "im": ims, "apoe": r[im_cols].astype(float).values,
        }))
    return pd.concat(rows, ignore_index=True)


def get_curve(haz: pd.DataFrame, vs30: int, imt: str, stat: str = "mean"):
    c = haz[(haz.vs30 == vs30) & (haz.imt == imt) & (haz.statistic == stat)]
    return c["im"].values, c["apoe"].values


def apoe_to_rate(apoe):
    """Annual probability of exceedance -> annual rate (Poisson)."""
    apoe = np.clip(apoe, 0, 1 - 1e-12)
    return -np.log1p(-apoe)


def im_at_poe(im, apoe, poe=0.10, years=50):
    """IM with a given probability of exceedance in `years` (log-log interp)."""
    target = -np.log1p(-poe) / years
    rate = apoe_to_rate(apoe)
    m = rate > 0
    return float(np.exp(np.interp(np.log(target), np.log(rate[m][::-1]), np.log(im[m][::-1]))))


# --------------------------------------------------------------------------
# 2. Fragility functions
# --------------------------------------------------------------------------
def lognormal_cdf(x, median, beta):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore"):
        return stats.norm.cdf(np.log(np.maximum(x, 1e-12) / median) / beta)


# HAZUS (FEMA) on-ground steel water tank, UNANCHORED, PGA-based (median g, beta)
# Damage state 'Extensive' = loss of contents / out of service -> sprinkler supply lost.
HAZUS_TANK_UNANCHORED_STEEL = {
    "slight": (0.15, 0.70),
    "moderate": (0.35, 0.75),
    "extensive": (0.68, 0.75),
    "complete": (0.95, 0.70),
}

# BRANZ SR304 (Collier 2013) Table 1: racking drift (%) vs Integrity failure time (min).
# Base (undamaged) wall = 69 min. Wall C did not fail (NF) at 69 min.
# Wall E was fire-tested while held at 1.5 % drift (racked to 2.2 %); max drift used.
SR304_TESTS = pd.DataFrame({
    "test": ["A", "B", "C", "D", "E", "F", "G"],
    "drift_pct": [1.0, 1.4, 0.9, 1.5, 2.2, 1.2, 1.3],
    "integrity_min": [30, 34, 69, 55, 20, 40, 36],
})
SR304_BASE_MIN = 69.0


def fit_pfp_fragility(threshold_ratio=0.6, beta_fixed=None):
    """Fit a lognormal drift fragility to SR304 tests (maximum likelihood).

    'Impaired' = integrity time < threshold_ratio x undamaged wall (69 min).
    With only 7 tests, beta is weakly constrained; optionally fix it.
    Returns (median_drift [ratio], beta, data used).
    """
    d = SR304_TESTS.drift_pct.values / 100.0
    y = (SR304_TESTS.integrity_min.values < threshold_ratio * SR304_BASE_MIN).astype(int)

    def nll(p):
        lnm = p[0]
        b = beta_fixed if beta_fixed else np.exp(p[1])
        pr = np.clip(stats.norm.cdf((np.log(d) - lnm) / b), 1e-9, 1 - 1e-9)
        return -np.sum(y * np.log(pr) + (1 - y) * np.log(1 - pr))

    x0 = [np.log(0.012), np.log(0.4)]
    res = optimize.minimize(nll, x0[:1] if beta_fixed else x0, method="Nelder-Mead")
    med = float(np.exp(res.x[0]))
    beta = float(beta_fixed if beta_fixed else np.exp(res.x[1]))
    return med, beta, pd.DataFrame({"drift": d, "impaired": y})


# Sprinkler piping SYSTEM fragility on peak floor acceleration (PFA, g), (median, beta).
# Soroushian et al. (2014) MCEER-14-0002, Tables 6-1 and 6-5, "All components" rows.
# 'extensive' = first significant leakage of pipe joints (system = series of components).
# case1 = benchmark wet system with solid braces; case5 = weakest case in the report.
SOROUSHIAN_PIPING = {
    "case1": {"slight": (0.47, 0.39), "moderate": (0.94, 0.39), "extensive": (1.26, 0.39)},
    "case5": {"slight": (0.18, 0.59), "moderate": (0.36, 0.59), "extensive": (0.55, 0.58)},
}


def piping_fragility_on_pga(pga_g, med_pfa, beta_cap, pfa_amp=2.0, beta_demand=0.4):
    """Sprinkler piping fragility expressed on PGA.

    PFA = pfa_amp x PGA (simple height amplification; ASCE 7-type factor 1 + 2z/h,
    so 2.0 represents mid-height and 3.0 the roof). Demand uncertainty beta_demand.
    """
    beta_tot = np.hypot(beta_cap, beta_demand)
    return lognormal_cdf(pga_g, med_pfa / pfa_amp, beta_tot)


# --------------------------------------------------------------------------
# 2b. Combining components: bounds on dependence
# --------------------------------------------------------------------------
def p_or(p1, p2, correlated=False):
    """P(at least one fails). Independent, or fully correlated (comonotonic) bound."""
    return np.maximum(p1, p2) if correlated else 1 - (1 - p1) * (1 - p2)


def p_and(p1, p2, correlated=False):
    """P(both fail). Independent, or fully correlated (comonotonic) bound."""
    return np.minimum(p1, p2) if correlated else p1 * p2


# --------------------------------------------------------------------------
# 3. Demand model: SA(T1) -> peak inter-storey drift (simplified, first mode)
# --------------------------------------------------------------------------
def sa_to_drift(sa_g, T1, n_storeys, storey_h=3.6, gamma1=1.3, kappa=1.5):
    """Peak inter-storey drift ratio from SA(T1) using the equal-displacement rule.

    Sd = SA*g*T1^2/(4 pi^2); roof disp = gamma1*Sd; IDR = kappa*roof/H.
    gamma1: first-mode participation; kappa: drift concentration factor.
    Valid as a first approximation for T1 >= ~0.5 s regular frames.
    """
    sd = np.asarray(sa_g) * G * T1 ** 2 / (4 * np.pi ** 2)
    return kappa * gamma1 * sd / (n_storeys * storey_h)


def pfp_fragility_on_sa(sa_g, T1, n_storeys, med_drift, beta_cap, beta_demand=0.4, kappa=1.5):
    """Fragility of fire-rated walls expressed directly on SA(T1).

    Combines capacity (drift) and demand (drift|SA) uncertainty: beta_tot = sqrt(bc^2 + bd^2).
    """
    sa_med = med_drift / sa_to_drift(1.0, T1, n_storeys, kappa=kappa)  # SA giving median drift
    beta_tot = np.hypot(beta_cap, beta_demand)
    return lognormal_cdf(sa_g, sa_med, beta_tot), sa_med, beta_tot


# --------------------------------------------------------------------------
# 4. Risk integral: annual rate of damage = integral P(DS|im) |d lambda(im)|
# --------------------------------------------------------------------------
def annual_rate(im, apoe, frag_fn):
    rate = apoe_to_rate(apoe)
    p = frag_fn(im)
    # midpoint rule over IM bins: sum P(DS|im_mid) * (lambda_i - lambda_{i+1})
    dlam = rate[:-1] - rate[1:]
    p_mid = 0.5 * (p[:-1] + p[1:])
    return float(np.sum(p_mid * np.clip(dlam, 0, None)))


def prob_in_years(rate, years=50):
    return 1 - np.exp(-rate * years)
