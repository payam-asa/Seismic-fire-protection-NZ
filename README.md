# Seismic-hazard-consistent reliability of fire protection systems in New Zealand buildings

**Prototype code (v0.1, November 2026)** · Payam Asadinia · ORCID [0009-0002-3953-6104](https://orcid.org/0009-0002-3953-6104)

This repository holds a small, transparent Python prototype that links **site-specific seismic hazard** (NZ NSHM 2022) to the **probability that fire protection systems are impaired by an earthquake**. It accompanies a PhD concept note prepared for the University of Canterbury.

The question it explores: New Zealand allows the fire resistance rating (FRR) of a building to be reduced by about 50% when sprinklers are installed. After an earthquake, both the sprinkler water supply and the passive fire protection (fire-rated walls, firestops) can be damaged at the same time. How likely is that, and how strongly does it depend on **where** the building is and **what soil** it sits on? A "sliding scale" that reduces the sprinkler dispensation with seismicity has been suggested (Baker et al., 2012), but it has not yet been quantified against the national hazard model.

![Summary figure](outputs/fig_fpsr_summary.png)

*Figure: (a) fragility functions used; (b) probability of impairment in 50 years, 5-storey building; (c) probability of impairment given design-level shaking (10% in 50 years).*

---

## Method

The workflow follows the performance-based earthquake engineering chain (IM → EDP → DM):

1. **Seismic hazard (IM).** Mean hazard curves from the NZ National Seismic Hazard Model 2022 (v1.0.4) for Auckland, Christchurch and Wellington, at Vs30 = 400 m/s and 250 m/s, for PGA, SA(0.5 s) and SA(1.0 s). Annual probability of exceedance is converted to annual rate with λ = −ln(1 − APoE).
2. **Active system: sprinkler water supply.** HAZUS fragility for unanchored steel storage tanks on PGA. The *Extensive* damage state (median 0.68 g, β = 0.75) is taken as loss of supply.
3. **Demand (EDP).** Peak inter-storey drift from SA(T₁) using an equal-displacement, first-mode estimate:
   Sd = SA·g·T₁²/(4π²), IDR = κ·Γ₁·Sd/H, with Γ₁ = 1.3, κ = 1.5 and storey height 3.6 m. Demand dispersion β_d = 0.4.
4. **Passive system: fire-rated plasterboard walls (DM).** A lognormal fragility fitted by maximum likelihood to the seven racking-then-fire tests in BRANZ SR 304 (Collier, 2013). "Failure" means post-earthquake integrity below 60% of the undamaged value (69 min). Fitted median drift = 1.00%, β_c = 0.4 (fixed). The fragility is combined with the drift demand with β_tot = √(β_c² + β_d²).
5. **Risk.** Annual rate of impairment λ = ∫ P(DS | IM) |dλ(IM)|, the 50-year probability 1 − exp(−50λ), and the conditional probability at the 10%-in-50-year intensity. "Both" assumes the two systems fail independently given IM (a simplification; see limitations).

## Results (5-storey building, T₁ = 0.5 s)

| City | Vs30 (m/s) | Tank, 50 yr | Wall, 50 yr | Tank \| DBE | Wall \| DBE | Both \| DBE |
|---|---|---|---|---|---|---|
| Auckland | 400 / 250 | 1.0% / 1.2% | 0.3% / 0.7% | 0.9% / 1.5% | ~0% / 0.3% | ~0% / ~0% |
| Christchurch | 400 / 250 | 11.3% / 13.3% | 4.2% / 7.2% | 24.5% / 26.2% | 9.7% / 19.5% | 2.4% / 5.1% |
| Wellington | 400 / 250 | 32.8% / 35.5% | 17.5% / 21.7% | 64.4% / 60.0% | 55.8% / 58.4% | 35.9% / 35.0% |

DBE = design-basis shaking (10% probability of exceedance in 50 years). Full results, including a 10-storey case, are in [`outputs/results.csv`](outputs/results.csv).

**Two observations:**

- Impairment probability rises by more than an order of magnitude from Auckland to Wellington. This supports a hazard-dependent (sliding-scale) sprinkler dispensation rather than a single national value.
- Site conditions matter: on softer soil (Vs30 = 250 m/s), the probability of wall impairment in Christchurch roughly doubles at design-level shaking. For taller buildings the effect is larger (10-storey, Vs30 = 250: 33% in Christchurch and 79% in Wellington).

**Sanity checks.** P(tank failure | PGA = 0.5 g) ≈ 34%, compared with roughly 40% of tanks damaged in Christchurch in 2011. The fitted wall median (1.0% drift) agrees with the break point reported in SR304. The 10%-in-50-year intensities match the NSHM uniform hazard spectra.

## Limitations (important)

This is an **indicative prototype**, not a design tool. Its purpose is to show that the question can be posed quantitatively and that the answer is sensitive to hazard and site.

- The tank fragility is a generic US (HAZUS) curve and is not specific to NZ tanks built to NZS 4541.
- The wall fragility rests on only seven tests from one wall system.
- The drift model is a simple first-mode estimate with assumed parameters. It is the weakest link and would be replaced by nonlinear time-history analysis in the PhD.
- Water mains, pumps, power, sprinkler piping and firestops are not yet included.
- Independence between the two systems given IM is assumed; in reality they are correlated through the same building response.
- Only the NSHM mean curve is used; epistemic uncertainty (fractiles) is not yet propagated.

## How to run

```bash
pip install -r requirements.txt
python run_analysis.py
```

Outputs are written to `outputs/` (`results.csv`, `fig_fpsr_summary.png`). Runs in a few seconds.

## Repository structure

```
fpsr.py               core functions: hazard loading, fragilities, drift model, risk integral
run_analysis.py       runs the three-city, two-site, two-building case study
data/nshm2022/        NSHM 2022 hazard curves and UHS (see data/README.md)
outputs/              results table and summary figure
```

## Planned extensions (PhD scope)

- Site-specific hazard and site response for soft-soil sites (HVSR- and Vs-based site characterisation).
- NZ-specific fragilities for sprinkler piping, bracing, tanks and firestops, using UC shake-table and BRANZ test data.
- Nonlinear structural analysis to replace the first-mode drift estimate, with correlated system failures.
- System-level reliability of the full fire safety system, and a proposal for a quantified sliding-scale dispensation.

## References

- Baker, G. B., Collier, P. C. R., Abu, A. K. & Houston, B. J. (2012). Post-earthquake structural design for fire – a New Zealand perspective. *Proceedings of the 7th International Conference on Structures in Fire (SiF 2012)*, Zurich, Switzerland.
- Collier, P. C. R. (2013). *Post-earthquake performance of passive fire protection systems*. BRANZ Study Report SR 304. BRANZ Ltd, Porirua, New Zealand.
- FEMA (2003). *HAZUS-MH MR4 Technical Manual, Earthquake Model*. Federal Emergency Management Agency, Washington, DC.
- Gerstenberger, M. C. et al. (2023). The 2022 Aotearoa New Zealand National Seismic Hazard Model: process, overview, and results. *Bulletin of the Seismological Society of America*, 114(1), 7–36. https://doi.org/10.1785/0120230182
- Rashid, M., Dhakal, R. P., Sullivan, T. J. & Yeow, T. Z. (2022). Seismic performance characterization of fire sprinkler piping systems through shake table testing. *Bulletin of the New Zealand Society for Earthquake Engineering*, 55(3), 167–182.
- Ye, Z., Abu, A., Fleischmann, C. & Dhakal, R. P. (2023). Performance of firestopping systems: state-of-the-art and research needs in earthquake-prone regions. *Developments in the Built Environment*, 15, 100218.

## Citation

If you use this code, please cite it using [`CITATION.cff`](CITATION.cff).

## Licence

Code: MIT (see [`LICENSE`](LICENSE)). NSHM data remain the property of GNS Science / Toka Tū Ake EQC; see [`data/README.md`](data/README.md).
