# Data: NZ National Seismic Hazard Model 2022

The files in `nshm2022/` were downloaded on 28 November 2026 from the NSHM hazard-curve tool (https://nshm.gns.cri.nz), model version 1.0.4.

| Site | Latitude | Longitude |
|---|---|---|
| Auckland | −36.87 | 174.77 |
| Christchurch | −43.53 | 172.63 |
| Wellington | −41.30 | 174.78 |

- `hazard-curves_<city>.csv`: annual probability of exceedance versus intensity (44 levels, 0.0001–10 g) for Vs30 = 250 and 400 m/s, 16 intensity measure types, and statistics mean, 0.05, 0.1, 0.9 and 0.95. Line 1 is metadata; line 2 is the header.
- `UHS-curves_<city>.csv`: uniform hazard spectra.

**Source and credit.** These results are produced by GNS Science / Te Pū Ao for the New Zealand National Seismic Hazard Model. All rights remain with the data owners. Please cite:

Gerstenberger, M. C. et al. (2023). The 2022 Aotearoa New Zealand National Seismic Hazard Model: process, overview, and results. *Bulletin of the Seismological Society of America*, 114(1), 7–36. https://doi.org/10.1785/0120230182

The data are redistributed here only so that the analysis can be reproduced. If you are the data owner and would prefer they be removed, please open an issue and they will be replaced with download instructions.
