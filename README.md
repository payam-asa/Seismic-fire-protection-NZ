# Seismic-hazard-consistent reliability of fire protection systems in New Zealand buildings

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24866823.svg)](https://doi.org/10.5281/zenodo.24866823)

**Prototype code (v0.2, November 2026)** · Payam Asadinia · ORCID [0009-0002-3953-6104](https://orcid.org/0009-0002-3953-6104)

This repository holds a small, transparent Python prototype that links **site-specific seismic hazard** (NZ NSHM 2022) to the **probability that fire protection systems are impaired by an earthquake**. It accompanies a PhD concept note prepared for the University of Canterbury.

The question it explores: New Zealand allows the fire resistance rating (FRR) of a building to be reduced by about 50% when sprinklers are installed. After an earthquake, both the sprinkler water supply and the passive fire protection (fire-rated walls, firestops) can be damaged at the same time. How likely is that, and how strongly does it depend on **where** the building is and **what soil** it sits on? A "sliding scale" that reduces the sprinkler dispensation with seismicity has been suggested (Baker et al., 2012), but it has not yet been quantified against the national hazard model.

![Summary figure](outputs/fig_fpsr_summary.png)

*Figure: (a) fragility functions used; (b) probability of impairment in 50 years, 5-storey building, with 5–95% NSHM hazard fractiles; (c) probability that both active and passive systems are impaired given design-level shaking, bounded by independent and fully correlated failures; (d) sensitivity of (c) to the main assumptions, Christchurch, Vs30 = 250 m/s.*

**New in v0.2:** sprinkler piping as a third component; dependence bounds; NSHM hazard fractiles; one-at-a-time sensitivity.

---

## Method

The workflow follows the performance-based earthquake engineering chain (IM → EDP → DM):

1. **Seismic hazard (IM).** Mean hazard curves from the NZ National Seismic Hazard Model 2022 (v1.0.4) for Auckland, Christchurch and Wellington, at Vs30 = 400 m/s and 250 m/s, for PGA, SA(0.5 s) and SA(1.0 s). Annual probability of exceedance is converted to annual rate with λ = −ln(1 − APoE).
2. **Active system: sprinkler water supply.** HAZUS fragility for unanchored steel storage tanks on PGA. The *Extensive* damage state (median 0.68 g, β = 0.75) is taken as loss of supply.
3. **Active system: sprinkler piping.** System fragility for first significant joint leakage from Soroushian et al. (2014), on peak floor acceleration (PFA): benchmark wet, solid-braced system, median 1.26 g, β = 0.39 (weakest case: 0.55 g, β = 0.58, used in the sensitivity). PFA is estimated as 2 × PGA (a simple height amplification, between ground and roof values), with demand dispersion 0.4. The **active system** is impaired if the tank **or** the piping fails.
4. **Demand (EDP).** Peak inter-storey drift from SA(T₁) using an equal-displacement, first-mode estimate:
   Sd = SA·g·T₁²/(4π²), IDR = κ·Γ₁·Sd/H, with Γ₁ = 1.3, κ = 1.5 and storey height 3.6 m. Demand dispersion β_d = 0.4.
5. **Passive system: fire-rated plasterboard walls (DM).** A lognormal fragility fitted by maximum likelihood to the seven racking-then-fire tests in BRANZ SR 304 (Collier, 2013). "Failure" means post-earthquake integrity below 60% of the undamaged value (69 min). Fitted median drift = 1.00%, β_c = 0.4 (fixed). The fragility is combined with the drift demand with β_tot = √(β_c² + β_d²).
6. **Risk.** Annual rate of impairment λ = ∫ P(DS | IM) |dλ(IM)|, the 50-year probability 1 − exp(−50λ), and the conditional probability at the 10%-in-50-year intensity (DBE). Because the components share the same shaking and building response, their failures are correlated; v0.2 reports two bounds: **independent** and **fully correlated** (comonotonic) failures.
7. **Uncertainty.** Results are repeated with the NSHM 5% and 95% fractile hazard curves, and each key assumption is varied one at a time (±20%) for one case.

## Results (5-storey building, T₁ = 0.5 s, mean hazard)

| City | Vs30 (m/s) | Active, 50 yr | Wall, 50 yr | Active \| DBE | Wall \| DBE | Both \| DBE (independent – correlated) |
|---|---|---|---|---|---|---|
| Auckland | 400 / 250 | 1.4% / 1.8% | 0.3% / 0.7% | 1.0% / 1.7% | ~0% / 0.3% | ~0% / ~0–0.3% |
| Christchurch | 400 / 250 | 16.3% / 19.1% | 4.2% / 7.2% | 40.8% / 43.6% | 9.7% / 19.5% | 4.0–9.7% / 8.5–19.5% |
| Wellington | 400 / 250 | 44.0% / 47.7% | 17.5% / 21.7% | 90.6% / 87.3% | 55.8% / 58.4% | 50.6–55.8% / 51.0–58.4% |

"Active" = sprinkler water supply or piping impaired. DBE = design-basis shaking (10% probability of exceedance in 50 years). Full results, including the 10-storey case and the 5% and 95% hazard fractiles, are in [`outputs/results.csv`](outputs/results.csv); the sensitivity data are in [`outputs/sensitivity.csv`](outputs/sensitivity.csv).

**Observations:**

- Impairment probability rises by more than an order of magnitude from Auckland to Wellington. This supports a hazard-dependent (sliding-scale) sprinkler dispensation rather than a single national value.
- Site conditions matter: on softer soil (Vs30 = 250 m/s), the probability of wall impairment in Christchurch roughly doubles at design-level shaking. For taller buildings the effect is larger (10-storey, Vs30 = 250: 33% in Christchurch and 79% in Wellington).
- Adding sprinkler piping raises the chance of losing the active system at design-level shaking in Christchurch from about 25% (tank only) to about 41–44%.
- Dependence matters: in Christchurch the probability that both systems are impaired roughly doubles from the independent to the fully correlated bound.
- In the sensitivity study, the **hazard uncertainty** (NSHM 5–95% fractiles: 0.4% to 30%) dominates, followed by the wall median drift and the drift model (κ). These are exactly the quantities the PhD would refine: site-specific hazard, NZ fragility tests and nonlinear structural analysis.

**Sanity checks.** P(tank failure | PGA = 0.5 g) ≈ 34%, compared with roughly 40% of tanks damaged in Christchurch in 2011. The fitted wall median (1.0% drift) agrees with the break point reported in SR 304 and with the minor damage observed up to 0.8–1.0% drift by Covi et al. (2024). The 10%-in-50-year intensities match the NSHM uniform hazard spectra. **One tension:** the US-calibrated piping fragility predicts more leakage at Christchurch intensities than the good performance of post-1996 NZS 4541 piping reported by Baker et al. (2012). This points to the need for NZ-specific piping fragilities.

## Limitations (important)

This is an **indicative prototype**, not a design tool. Its purpose is to show that the question can be posed quantitatively and that the answer is sensitive to hazard and site.

- The tank and piping fragilities are US curves (HAZUS; a US hospital system) and are not specific to NZ systems built to NZS 4541.
- PFA = 2 × PGA is a simple assumption; real floor accelerations depend on height and building period.
- The wall fragility rests on only seven tests from one wall system.
- The drift model is a simple first-mode estimate with assumed parameters. It is the weakest link and would be replaced by nonlinear time-history analysis in the PhD.
- Water mains, pumps, power, sprinkler risers (drift-sensitive) and firestops are not yet included.
- Dependence between components is represented only by two bounds (independent and fully correlated), not by a calibrated correlation model.
- Hazard uncertainty is represented by the 5% and 95% fractile curves only; fragility and model uncertainty are explored one at a time.

## How to run

```bash
pip install -r requirements.txt
python run_analysis.py
```

Or open **`run_analysis.ipynb`** in Jupyter and choose *Kernel → Restart & Run All*; change assumptions in its *Parameters* cell.

Outputs are written to `outputs/` (`results.csv`, `sensitivity.csv`, `fig_fpsr_summary.png`). Runs in a few seconds.

## Repository structure

```
fpsr.py               core functions: hazard loading, fragilities, drift model, risk integral
run_analysis.py       runs the three-city, two-site, two-building case study
run_analysis.ipynb    the same analysis as a Jupyter notebook
data/nshm2022/        NSHM 2022 hazard curves and UHS (see data/README.md)
outputs/              results, sensitivity table and summary figure
```

## Planned extensions (PhD scope)

- Site-specific hazard and site response for soft-soil sites (HVSR- and Vs-based site characterisation).
- NZ-specific fragilities for sprinkler piping, bracing, tanks and firestops, using UC shake-table and BRANZ test data.
- Nonlinear structural analysis to replace the first-mode drift estimate, with correlated system failures.
- System-level reliability of the full fire safety system, and a proposal for a quantified sliding-scale dispensation.

## References

- Baker, G. B., Collier, P. C. R., Abu, A. K. & Houston, B. J. (2012). Post-earthquake structural design for fire – a New Zealand perspective. *Proceedings of the 7th International Conference on Structures in Fire (SiF 2012)*, Zurich, Switzerland.
- Collier, P. C. R. (2013). *Post-earthquake performance of passive fire protection systems*. BRANZ Study Report SR 304. BRANZ Ltd, Porirua, New Zealand.
- Covi, P., Tondini, N., Lamperti Tornaghi, M., Molina, F.-J., Pegon, P. & Tsionis, G. (2024). Seismic experimental analysis of a full-scale steel building with passive fire protections. *Engineering Structures*, 300, 117203. https://doi.org/10.1016/j.engstruct.2023.117203
- FEMA (2003). *HAZUS-MH MR4 Technical Manual, Earthquake Model*. Federal Emergency Management Agency, Washington, DC.
- Gerstenberger, M. C. et al. (2023). The 2022 Aotearoa New Zealand National Seismic Hazard Model: process, overview, and results. *Bulletin of the Seismological Society of America*, 114(1), 7–36. https://doi.org/10.1785/0120230182
- Rashid, M., Dhakal, R. P., Sullivan, T. J. & Yeow, T. Z. (2022). Seismic performance characterization of fire sprinkler piping systems through shake table testing. *Bulletin of the New Zealand Society for Earthquake Engineering*, 55(3), 167–182.
- Soroushian, S., Maragakis, E. M., Zaghi, A. E., Echevarria, A., Tian, Y. & Filiatrault, A. (2014). *Comprehensive analytical seismic fragility of fire sprinkler piping systems*. Technical Report MCEER-14-0002, University at Buffalo.
- Soroushian, S., Zaghi, A. E., Maragakis, E. M., Echevarria, A., Tian, Y. & Filiatrault, A. (2015). Seismic fragility study of fire sprinkler piping systems with grooved fit joints. *Journal of Structural Engineering*, 141(6), 04014157. https://doi.org/10.1061/(ASCE)ST.1943-541X.0001122
- Wang, T., Shang, Q., Chen, X. & Li, J. (2019). Experiments and fragility analyses of piping systems connected by grooved fit joints with large deformability. *Frontiers in Built Environment*, 5, 49. https://doi.org/10.3389/fbuil.2019.00049
- Ye, Z., Abu, A., Fleischmann, C. & Dhakal, R. P. (2023). Performance of firestopping systems: state-of-the-art and research needs in earthquake-prone regions. *Developments in the Built Environment*, 15, 100218.

## Citation

If you use this code, please cite the archived release on Zenodo:

Asadinia, P. (2026). *Seismic-hazard-consistent reliability of fire protection systems in New Zealand buildings (prototype)* (Version v0.2.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24866824

To cite all versions, use the concept DOI [10.5281/zenodo.24866823](https://doi.org/10.5281/zenodo.24866823), which always resolves to the latest release. Citation metadata is also in [`CITATION.cff`](CITATION.cff).

## Licence

Code: MIT (see [`LICENSE`](LICENSE)). NSHM data remain the property of GNS Science / Toka Tū Ake EQC; see [`data/README.md`](data/README.md).
