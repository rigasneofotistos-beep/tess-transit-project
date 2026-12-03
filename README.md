# TESS transit project

Transit analyses of hot Jupiters from public NASA TESS data, written from scratch in Python: light-curve cleaning, detrending, period search, a custom limb-darkened transit model, MCMC uncertainties and individual transit times. Each planet is compared with published analyses, and disagreements are reported, not tuned away.

| Planet | Notebook | Main result |
|---|---|---|
| [WASP-18 b](#wasp-18-b) | `01_first_lightcurve.ipynb` | Rp/Rs, a/Rs, b within 0.5σ of Deline et al. (2025) |
| [WASP-19 b](#wasp-19-b) | `03_WASP19b_pipeline.ipynb` | 198 transit times 2019–2026: no orbital decay (dP/dt = 0.4 ± 2.9 ms/yr) |

**Setup:** Python 3.12, `python -m venv .venv`, then `.venv\Scripts\pip install -r requirements.txt`.

---

## WASP-18 b

I measured the orbit and size of the hot Jupiter WASP-18 b from TESS Sectors 2 and 3 (2-min cadence) and compared my results with published analyses. The aim was to build and check a full analysis pipeline on a known planet before applying it to harder targets.

![Transit fit](figures/transit_fit.png)

### Method
1. Downloaded the SPOC light curve from MAST with `lightkurve`.
2. Removed slow trends with a Savitzky–Golay filter, masking the transits so the filter would not distort them.
3. Found the period with a Box Least Squares periodogram.
4. Measured the time of each of 27 complete transits and fitted a straight line to get the period (O − C diagram below).
5. Wrote my own transit model with quadratic limb darkening (fixed to Claret 2017 values) and a free baseline.
6. Estimated uncertainties with MCMC (`emcee`, 24 walkers × 1,500 steps).

### Results

| Parameter | This work (Sectors 2+3) | Deline et al. (2025) | Shporer et al. (2019) |
|---|---|---|---|
| Period P [d] | 0.9414599 ± 0.0000032 | — | 0.9414526 ± 0.0000016 |
| Rp/Rs | 0.09752 ± 0.00014 | 0.09757 ± 0.00013 | 0.09716 ± 0.00014 |
| a/Rs | 3.483 ± 0.022 | 3.493 ± 0.011 | 3.562 ± 0.022 |
| Impact parameter b | 0.359 ± 0.017 | 0.3605 ± 0.009 | 0.318 ± 0.019 |

My results agree within 0.5σ with Deline et al. (2025), the most complete analysis to date (5 TESS sectors, CHEOPS, free limb darkening). With one sector, a/Rs and b differed from Shporer et al. (2019) by about 3σ; adding Sector 3 reduced this to 2.5σ. Deline et al. report a similar offset from Shporer et al., so the earlier tension is not specific to my method.

![O − C](figures/o_minus_c.png)
![Corner plot](figures/corner.png)

### What I learned from the errors
- **Detrending can distort transits.** Without a transit mask, four transits near data gaps came out too shallow.
- **The baseline matters.** Fixing the out-of-transit flux at exactly 1 made the planet 1.7% too large. A free baseline (−332 ppm) brought Rp/Rs in line with the literature.
- **A search method is not a measurement method.** The BLS period was limited by its grid; individual transit times gave a period good to 0.3 s.

### Limitations and next steps
- Sectors 2 and 3 only; my uncertainties are probably slightly underestimated (fixed limb darkening, no correlated-noise model).
- Next: done for WASP-19 b (below); the pipeline is then applied to a series of hot Jupiters searched for orbital decay, starting with WASP-12 b.

---

## WASP-19 b

WASP-19 b orbits its star in 18.9 hours, one of the shortest periods known for a hot Jupiter, which makes it a classic target in the search for **orbital decay**: if tides shrink the orbit, transits arrive a little earlier each year. I fitted the transit shape in TESS Sector 36 and then timed every complete transit in all seven 2-min TESS sectors from 2019 to 2026.

![Transit fit](figures/wasp-19/s7_transit_fit.png)

### Method
The pipeline in `03_WASP19b_pipeline.ipynb` is written so that only a Config cell changes between targets. What is new compared with WASP-18 b:
- **Transit mask chosen by test, not by guess.** The detrending was repeated with masks of 0–0.2 d; the transit depth is stable once the mask is wider than the transit, and the final mask is 1.5 × the expected duration (2.5 h).
- **Data selection is explicit.** Points are kept only for finite flux and positive uncertainties within ±0.15 d of mid-transit; outliers are reported, none removed.
- **Longer, checked MCMC.** 32 walkers × 4,000 steps; the chain is 79 autocorrelation times long (target > 50).
- **Multi-sector timing.** Each complete transit in Sectors 9, 36, 62, 63, 89, 90 and 99 is timed with the Sector 36 shape; a constant period is compared with a changing one by ΔBIC.

### Results

| Parameter | This work (Sector 36) | Wong et al. (2020, Sector 9) | Difference |
|---|---|---|---|
| Period P [d] | 0.788843 ± 0.000011 | 0.788846 ± 0.000011 | 0.2σ |
| Rp/Rs | 0.14409 ± 0.00075 | 0.15244 ± 0.00087 | **7.3σ** |
| a/Rs | 3.540 ± 0.056 | 3.606 ± 0.060 | 0.8σ |
| Impact parameter b | 0.653 ± 0.016 | 0.638 ± 0.017 | 0.7σ |
| Inclination i [°] | 79.37 ± 0.43 | 79.80 ± 0.44 | 0.7σ |

**No orbital decay in TESS alone.** 198 transits over 6.9 years give P = 0.78883895 ± 0.00000003 d, with timing scatter matching the error bars (reduced χ² = 1.06). The fitted period change is dP/dt = 0.4 ± 2.9 ms/yr, consistent with zero, and a changing period is not preferred (ΔBIC = −5.3). Decay faster than about 6 ms/yr (2σ) is excluded; for comparison, WASP-12 b's orbit shrinks by about 29 ms/yr.

![O − C 2019–2026](figures/wasp-19/s8_multisector_oc.png)

### The Rp/Rs disagreement
All orbital geometry agrees with Wong et al. (2020) within 1σ, but the radius ratio does not. I checked it step by step on Sector 9, the sector they analysed:

| Sector 9 | Rp/Rs | Mid-transit depth [ppm] |
|---|---|---|
| This work, PDCSAP flux | 0.14670 ± 0.00066 | 22,891 |
| This work, SAP flux + their 10.73% dilution correction | 0.14747 ± 0.00067 | 23,128 |
| This work, + their detrending (0.5 d trim, polynomial per segment) | 0.14799 ± 0.00077 | 23,163 |
| Wong et al. (2020) | 0.15244 ± 0.00087 | 23,240, defined as (Rp/Rs)² |

- **Established:** the literature value is quoted correctly (their Table 1, Fit B), and copying their data choices reproduces their transit *depth* to 0.3%. The data agree.
- **Likely:** the gap lies in converting depth to Rp/Rs. At b ≈ 0.65 the planet covers a part of the star brighter than average (limb darkening), so the depth is ≈ 7.5% larger than (Rp/Rs)². Their Rp/Rs behaves as if this factor were left out. The same transit model reproduced Deline et al. (2025) for WASP-18 b, so a bug in my model is unlikely, but I have not confirmed this with an independent code.
- **Hypothesis:** Sectors 9 and 36 differ by 2.6σ in Rp/Rs (0.1467 vs 0.1441). This could be star spots changing the depth, as Wong et al. suggest, but it is not established here.

The default remains the SPOC PDCSAP flux: the method choice moves Rp/Rs by only 0.0013, and PDCSAP gives cleaner transit times. The checks are in `03b_…`, `03c_…` and `03d_…` notebooks.

### Limitations and next steps
- Limb darkening is fixed (Claret 2018) and there is no correlated-noise model, so uncertainties are probably somewhat underestimated.
- The decay limit uses TESS only; adding published ground-based times from 2010 onwards would tighten it considerably.
- Next: turn the pipeline into a reusable module and validate the decay test on WASP-12 b, whose orbital decay is well established.

---

## Tools
Python 3.12 · lightkurve · numpy · scipy · emcee · corner · matplotlib
